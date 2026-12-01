#!/usr/bin/env python3
"""Audit final HSE energies along the archived deformation paths.

Initial extraction: python scripts/analyze_deformation_energy.py --repo ../repo
Standalone regeneration: python scripts/analyze_deformation_energy.py

The self-contained gzip JSON cache preserves the source energy strings, source
line numbers, executed input, actual broadening history, and joined descriptors.
Only uncorrected final energies define the primary relative-energy curves. The
printed Gaussian-smearing corrections are diagnostics, not error bounds or a
validated zero-temperature/free-energy extrapolation. No elastic constants,
stress derivatives, transition barriers, or stability conclusions are computed.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data"
FIGURES = BASE / "figures"
CACHE = DATA / "deformation_energy_source_cache.json.gz"
NUMBER = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
COLORS = {"compression": "#087F8C", "strain": "#C16C31"}
NAVY, GRAY = "#12263F", "#526277"
MODELS = [("sheet", "x", "Sheet: x direction"),
          ("sheet", "y", "Sheet: y direction"),
          ("nanotubes", "armchair", "Armchair nanotube"),
          ("nanotubes", "zigzag", "Zigzag nanotube"),
          ("ribbons", "armchair", "Armchair ribbon"),
          ("ribbons", "zigzag", "Zigzag ribbon")]
PEAKS = {("sheet", "x", "strain", 9): "Principal gap maximum",
         ("ribbons", "armchair", "strain", 10): "Principal gap maximum",
         ("ribbons", "zigzag", "compression", 7): "Principal gap maximum"}
ENDPOINTS = {("nanotubes", "zigzag", "compression", 19): "Pre-ovality endpoint",
             ("nanotubes", "zigzag", "compression", 20): "Ovalized endpoint",
             ("ribbons", "zigzag", "compression", 19): "Pre-buckling endpoint",
             ("ribbons", "zigzag", "compression", 20): "Buckled endpoint"}


def sha(value: str | bytes) -> str:
    return hashlib.sha256(value.encode() if isinstance(value, str) else value).hexdigest()


def clean(value):
    """JSON-native, strict finite values; preserve floating precision."""
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def ffloat(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def last_match(pattern, text, optional=False):
    matches = list(re.finditer(pattern, text, re.MULTILINE))
    if not matches:
        if optional:
            return None
        raise ValueError(f"Missing mandatory source field: {pattern}")
    m = matches[-1]
    return {"value": m.group(1), "line": text[:m.start()].count("\n") + 1,
            "text": m.group(0).strip()}


def extract_one(path: Path) -> dict:
    raw = path.read_bytes()
    text = raw.decode(errors="replace")
    lines = text.splitlines()
    # Exact compact records contain eV only (exclude earlier Ha+eV iterations).
    fields = {}
    for key, label in [("uncorrected", "Total energy uncorrected"),
                       ("corrected", "Total energy corrected"),
                       ("free", "Electronic free energy")]:
        fields[key] = last_match(r"^\s*\| " + label + r"\s*:\s*(" + NUMBER + r")\s+eV.*$", text)
    if not (fields["uncorrected"]["line"] + 1 == fields["corrected"]["line"]
            and fields["corrected"]["line"] + 1 == fields["free"]["line"]):
        raise ValueError(f"Compact final energy triplet is not contiguous: {path}")
    initial = last_match(r"^.*Defaulting to Gaussian broadening, width\s*=\s*(" + NUMBER + r") eV\..*$", text)
    broadening = [{**initial, "event": "default", "width_eV": ffloat(initial["value"])}]
    for m in re.finditer(r"^.*Adjusted the occupation broadening width.*New value:\s*(" + NUMBER + r") eV\..*$", text, re.MULTILINE):
        broadening.append({"value": m.group(1), "line": text[:m.start()].count("\n") + 1,
                           "text": m.group(0).strip(), "event": "automatic adjustment",
                           "width_eV": ffloat(m.group(1))})
    broadening.sort(key=lambda v: v["line"])
    assert broadening[-1]["line"] < fields["uncorrected"]["line"]
    # Read the verbatim executed control; current archived control may be edited.
    begin = next(i for i, s in enumerate(lines) if "Parsing control.in (first pass" in s)
    begin = next(i for i in range(begin + 1, len(lines)) if re.fullmatch(r"\s*-{20,}\s*", lines[i])) + 1
    end = next(i for i in range(begin, len(lines)) if "Completed first pass over input file control.in" in lines[i]) - 1
    echoed_control = "\n".join(lines[begin:end]) + "\n"
    active = [" ".join(s.split("#", 1)[0].split()) for s in echoed_control.splitlines()]
    active = [s for s in active if s and not re.fullmatch(r"-+", s)]
    # Output directives and the band-only exact-exchange version cannot alter SCF energy.
    scf_active = [s for s in active if s.split()[0] not in {"output", "exx_band_structure_version"}]
    species_index = next(i for i, s in enumerate(scf_active) if s.startswith("species "))
    default_rho = last_match(r"^.*FHI-aims chose sc_accuracy_rho\s*=\s*(" + NUMBER + r")\s*\..*$", text)
    adjusted_rho = last_match(r"^.*(?:Adjusted|adjusted).*sc_accuracy_rho.*?(" + NUMBER + r").*$", text, optional=True)
    entropy = last_match(r"^\s*\| Entropy correction\s*:\s*" + NUMBER + r"\s+Ha\s+(" + NUMBER + r") eV.*$", text)
    delta_e = last_match(r"^\s*\| Change of total energy\s*:\s*(" + NUMBER + r") eV.*$", text)
    density = last_match(r"^\s*\| Change of charge density\s*:\s*(" + NUMBER + r").*$", text)
    uuid = re.search(r"^\s*aims_uuid\s*:\s*(\S+)", text, re.MULTILINE).group(1)
    version = re.search(r"^.*FHI-aims version.*$", text, re.MULTILINE)
    return {"aims_sha256": sha(raw), "aims_size_bytes": len(raw), "aims_uuid": uuid,
            "version_record": version.group(0).strip() if version else "",
            "energy_records": fields, "broadening_history": broadening,
            "actual_smearing_width_eV": broadening[-1]["width_eV"],
            "smearing_scheme": "Gaussian", "executed_control": echoed_control,
            "active_scf_settings": scf_active, "scf_settings_sha256": sha("\n".join(scf_active)),
            "species_settings_sha256": sha("\n".join(scf_active[species_index:])),
            "default_density_threshold": default_rho, "adjusted_density_record": adjusted_rho,
            "last_printed_entropy_correction": entropy, "last_delta_energy": delta_e,
            "last_density_residual": density,
            "normal_termination": "Have a nice day." in text,
            "scf_converged": "Self-consistency cycle converged." in text,
            "final_forces_requested": "No forces will be calculated." not in text,
            "final_relaxation_requested": "Geometry relaxation not requested: no relaxation will be performed." not in text}


def make_cache(repo: Path) -> dict:
    canonical_path = DATA / "canonical_band_runs.csv"
    canonical = pd.read_csv(canonical_path)
    assert len(canonical) == 252 and canonical.path.is_unique
    shape = pd.read_csv(DATA / "shape_geometry.csv").set_index("path")
    bonds = pd.read_csv(DATA / "bond_summary.csv").set_index("path")
    audit = json.loads((BASE / "audit/methods_log_audit.json").read_text())
    lineage = json.loads((BASE / "audit/methods_geometry_lineage.json").read_text())
    audit = {(r["series"], r["nominal"]): r for r in audit}
    lineage = {(r["series"], r["nominal"]): r["matches"] for r in lineage}
    rows = []
    for _, row in canonical.iterrows():
        parts = row.path.split("/")
        idx = next(i for i, p in enumerate(parts) if p.endswith("%"))
        source_series = "/".join(parts[1:idx])
        key = source_series, int(row.magnitude_pct)
        source = extract_one(repo / row.path / "aims.out")
        rows.append({"canonical": clean(row.to_dict()), "shape": clean(shape.loc[row.path].to_dict()),
                     "bonds": clean(bonds.loc[row.path].to_dict()), "audit": audit[key],
                     "geometry_lineage": lineage[key], "source": source})
    cache = {"schema_version": 1, "repository_commit": "9506c3207c1b332fb8adab2bf18742e1a0e05216",
             "canonical_csv_sha256": sha(canonical_path.read_bytes()),
             "definition": "Final HSE single-point energies along archived geometry paths; branch-specific zero reference.",
             "records": rows}
    with gzip.GzipFile(CACHE, "wb", mtime=0) as stream:
        stream.write(json.dumps(clean(cache), indent=2, allow_nan=False).encode())
    return cache


def derive(cache: dict) -> pd.DataFrame:
    rows = []
    for record in cache["records"]:
        c, s, sh, a, b = (record[k] for k in ("canonical", "source", "shape", "audit", "bonds"))
        row = {k: c[k] for k in ["path", "system", "orientation", "mode", "magnitude_pct", "actual_strain_pct",
                                "nC", "nH", "basis", "k_grid", "xc", "spin", "signed_path_gap_eV", "path_gap_eV"]}
        row["series"] = "/".join(str(row[k]) for k in ["system", "orientation", "mode"])
        for kind in ("uncorrected", "corrected", "free"):
            row[f"energy_{kind}_eV"] = ffloat(s["energy_records"][kind]["value"])
            row[f"energy_{kind}_source_line"] = s["energy_records"][kind]["line"]
        row["canonical_energy_eV"] = c["total_energy_eV"]
        row["canonical_energy_difference_eV"] = row["energy_uncorrected_eV"] - c["total_energy_eV"]
        for k in ("aims_sha256", "aims_uuid", "scf_settings_sha256", "species_settings_sha256",
                  "actual_smearing_width_eV", "smearing_scheme", "normal_termination", "scf_converged",
                  "final_forces_requested", "final_relaxation_requested"):
            row[k] = s[k]
        row["actual_smearing_source_line"] = s["broadening_history"][-1]["line"]
        row["smearing_automatically_adjusted"] = len(s["broadening_history"]) > 1
        row["last_density_residual"] = ffloat(s["last_density_residual"]["value"])
        row["last_delta_total_energy_eV"] = ffloat(s["last_delta_energy"]["value"])
        row["printed_entropy_correction_eV"] = ffloat(s["last_printed_entropy_correction"]["value"])
        row["smoothing_correction_eV"] = row["energy_corrected_eV"] - row["energy_uncorrected_eV"]
        row["electronic_free_minus_uncorrected_eV"] = row["energy_free_eV"] - row["energy_uncorrected_eV"]
        row["corrected_midpoint_identity_residual_eV"] = row["energy_corrected_eV"] - (row["energy_uncorrected_eV"] + row["energy_free_eV"]) / 2
        row["geometry_route"] = "HSE06 light geometry -> HSE06 tight energy" if c["system"] == "sheet" else "PBE light geometry -> HSE06 intermediate energy"
        row["exact_precursor_geometry_matches"] = ";".join(record["geometry_lineage"])
        if not record["geometry_lineage"]:
            row["geometry_route"] = "PBE intermediate input matches final; no exact precursor endpoint match"
        row["precursor_stage"] = a["precursor_stage"]
        for k in ("precursor_geometry_converged", "precursor_final_max_force_eV_A"):
            row[k] = a[k]
        for k in ("precursor_geometry_provisional", "reference_geometry_provisional",
                  "carbon_out_of_plane_rms_A", "carbon_out_of_plane_peak_to_peak_A", "carbon_transverse_width_A",
                  "tube_mean_radius_A", "tube_radius_std_A", "tube_pca_ovality"):
            row[k] = sh[k]
        for k in ("cc_CV_pct", "cc_max_A", "n_new_cc_contacts_lt1p85A", "n_reference_cc_edges_gt1p85A"):
            row[k] = b[k]
        selected_key = row["system"], row["orientation"], row["mode"], int(row["magnitude_pct"])
        row["selected_role"] = PEAKS.get(selected_key, ENDPOINTS.get(selected_key, ""))
        rows.append(row)
    frame = pd.DataFrame(rows)
    for series, group in frame.groupby("series"):
        zero = group.loc[group.magnitude_pct == 0]
        assert len(zero) == 1 and group.nC.nunique() == 1 and group.nH.nunique() == 1
        zero = zero.iloc[0]
        for kind in ("uncorrected", "corrected", "free"):
            frame.loc[group.index, f"delta_{kind}_eV_per_C"] = (group[f"energy_{kind}_eV"] - zero[f"energy_{kind}_eV"]) / group.nC
        frame.loc[group.index, "zero_reference_path"] = zero.path
        frame.loc[group.index, "zero_reference_uncorrected_eV"] = zero.energy_uncorrected_eV
        frame.loc[group.index, "branch_scf_input_identical"] = group.scf_settings_sha256.nunique() == 1
        frame.loc[group.index, "branch_species_input_identical"] = group.species_settings_sha256.nunique() == 1
        frame.loc[group.index, "branch_smearing_width_identical"] = group.actual_smearing_width_eV.nunique() == 1
    frame["relative_smoothing_shift_meV_per_C"] = 1000 * (frame.delta_corrected_eV_per_C - frame.delta_uncorrected_eV_per_C)
    frame["relative_free_energy_shift_meV_per_C"] = 1000 * (frame.delta_free_eV_per_C - frame.delta_uncorrected_eV_per_C)
    assert frame.canonical_energy_difference_eV.abs().max() < 1e-8
    assert frame.corrected_midpoint_identity_residual_eV.abs().max() < 2e-9
    assert frame.normal_termination.all() and frame.scf_converged.all()
    assert not frame.final_forces_requested.any() and not frame.final_relaxation_requested.any()
    return frame.sort_values(["system", "orientation", "mode", "magnitude_pct"]).reset_index(drop=True)


def summaries(frame: pd.DataFrame, cache: dict):
    branch_rows = []
    for series, g in frame.groupby("series", sort=True):
        r = {"series": series, "n_states": len(g), "nC": int(g.nC.iloc[0]), "nH": int(g.nH.iloc[0]),
             "basis": g.basis.iloc[0], "k_grid": g.k_grid.iloc[0],
             "scf_input_hash_count": g.scf_settings_sha256.nunique(),
             "species_input_hash_count": g.species_settings_sha256.nunique(),
             "smearing_widths_eV": ";".join(map(str, sorted(g.actual_smearing_width_eV.unique()))),
             "smearing_0p01_nominal_points": ";".join(map(lambda v: str(int(v)), g.loc[g.actual_smearing_width_eV == 0.01, "magnitude_pct"])),
             "reference_provisional": bool(g.reference_geometry_provisional.any()),
             "min_delta_energy_eV_per_C": g.delta_uncorrected_eV_per_C.min(),
             "max_delta_energy_eV_per_C": g.delta_uncorrected_eV_per_C.max(),
             "max_abs_relative_smoothing_shift_meV_per_C": g.relative_smoothing_shift_meV_per_C.abs().max(),
             "max_abs_last_scf_energy_change_eV": g.last_delta_total_energy_eV.abs().max()}
        branch_rows.append(r)
    branches = pd.DataFrame(branch_rows)
    branches.to_csv(DATA / "deformation_energy_branch_audit.csv", index=False, float_format="%.12g")
    selected = frame.loc[frame.selected_role != ""].copy()
    selected.to_csv(DATA / "deformation_energy_selected_points.csv", index=False, float_format="%.17g")
    jumps = []
    for system in ("nanotubes", "ribbons"):
        g = frame.loc[(frame.system == system) & (frame.orientation == "zigzag") & (frame["mode"] == "compression")].set_index("magnitude_pct")
        a, b = g.loc[19], g.loc[20]
        jumps.append({"system": system, "orientation": "zigzag", "mode": "compression", "from_nominal_pct": 19, "to_nominal_pct": 20,
                      "from_actual_strain_pct": a.actual_strain_pct, "to_actual_strain_pct": b.actual_strain_pct,
                      "delta_energy_20_minus_19_eV_per_C": b.delta_uncorrected_eV_per_C - a.delta_uncorrected_eV_per_C,
                      "signed_path_gap_19_eV": a.signed_path_gap_eV, "signed_path_gap_20_eV": b.signed_path_gap_eV,
                      "plane_rms_19_A": a.carbon_out_of_plane_rms_A, "plane_rms_20_A": b.carbon_out_of_plane_rms_A,
                      "ovality_19": a.tube_pca_ovality, "ovality_20": b.tube_pca_ovality,
                      "smoothing_change_20_minus_19_meV_per_C": b.relative_smoothing_shift_meV_per_C - a.relative_smoothing_shift_meV_per_C})
    pd.DataFrame(jumps).to_csv(DATA / "deformation_energy_endpoint_jumps.csv", index=False, float_format="%.14g")
    # Descriptive within-branch associations only, not pooled compositions or causal tests.
    correlations = []
    for series, g in frame.groupby("series"):
        if g.reference_geometry_provisional.any():
            continue
        for descriptor in ("signed_path_gap_eV", "cc_CV_pct", "carbon_out_of_plane_rms_A", "tube_pca_ovality"):
            sub = g[["delta_uncorrected_eV_per_C", descriptor]].dropna()
            if len(sub) < 3 or sub[descriptor].std() < 1e-12:
                continue
            correlations.append({"series": series, "descriptor": descriptor, "n": len(sub),
                                 "pearson_r": sub.corr(method="pearson").iloc[0, 1],
                                 "spearman_r": sub.corr(method="spearman").iloc[0, 1],
                                 "interpretation": "Descriptive co-variation along one strain path; no causality or significance test"})
    pd.DataFrame(correlations).to_csv(DATA / "deformation_energy_descriptive_correlations.csv", index=False, float_format="%.12g")
    hashes = {}
    for record in cache["records"]:
        s = record["source"]
        hashes.setdefault(s["scf_settings_sha256"], {"active_scf_settings": s["active_scf_settings"], "paths": []})["paths"].append(record["canonical"]["path"])
    validation = {"n_states": len(frame), "n_branches": frame.series.nunique(),
                  "n_normal_termination": int(frame.normal_termination.sum()), "n_scf_converged": int(frame.scf_converged.sum()),
                  "canonical_max_abs_energy_difference_eV": frame.canonical_energy_difference_eV.abs().max(),
                  "max_corrected_midpoint_identity_residual_eV": frame.corrected_midpoint_identity_residual_eV.abs().max(),
                  "occupation_width_counts": frame.actual_smearing_width_eV.value_counts().to_dict(),
                  "max_abs_relative_smoothing_shift_meV_per_C": frame.relative_smoothing_shift_meV_per_C.abs().max(),
                  "max_abs_relative_free_energy_shift_meV_per_C": frame.relative_free_energy_shift_meV_per_C.abs().max(),
                  "n_reference_provisional_excluded_from_correlations": int(frame.reference_geometry_provisional.sum()),
                  "all_final_runs_singlepoint_no_force_requested": True,
                  "scf_input_groups": hashes,
                  "definition": "delta_uncorrected = (E_uncorrected(state) - E_uncorrected(own branch zero))/N_C",
                  "caveats": ["HSE energies are evaluated on HSE-light sheet geometries or predominantly PBE-light 1D geometries, not relaxed at the final numerical level.",
                              "Gaussian occupation widths are automatically selected and differ at some states; smearing shifts are diagnostic differences, not certified uncertainty bounds.",
                              "Printed corrected and electronic-free energies are retained for audit only, not used as validated zero-temperature energies or physical finite-temperature free energies.",
                              "Curves do not establish elastic constants, stress, mechanical/dynamical stability, transition barriers, or cross-composition energetic rankings.",
                              "Zigzag-ribbon tensile branch inherits a provisional zero geometry; all 21 states are excluded from reference-based correlations."]}
    (DATA / "deformation_energy_validation.json").write_text(json.dumps(clean(validation), indent=2, allow_nan=False) + "\n")


def plot_sweeps(frame: pd.DataFrame):
    FRAME_WIDTH = 1.15
    TICK_WIDTH = 1.05
    TICK_LENGTH = 4.0
    TITLE_SIZE = 8.0
    EXPORT_DPI = 600
    PANEL_GAP_X = 0.18
    PANEL_GAP_Y = 0.24
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5,
                         "axes.labelsize": 8.5, "axes.titlesize": TITLE_SIZE,
                         "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
                         "axes.edgecolor": "#26323B", "axes.labelcolor": "black",
                         "text.color": "black", "xtick.color": "black", "ytick.color": "black",
                         "axes.spines.top": True, "axes.spines.right": True,
                         "axes.linewidth": FRAME_WIDTH, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.7), sharex=True)
    for panel, (ax, (system, orient, title)) in enumerate(zip(axes.flat, MODELS)):
        g = frame.loc[(frame.system == system) & (frame.orientation == orient)]
        for mode, branch in g.groupby("mode"):
            branch = branch.sort_values("actual_strain_pct")
            provisional = branch.reference_geometry_provisional.any()
            ax.plot(branch.actual_strain_pct, branch.delta_uncorrected_eV_per_C,
                    color=COLORS[mode], lw=1.5, linestyle="--" if provisional else "-",
                    marker="o", markersize=2.7, markerfacecolor="white" if provisional else COLORS[mode],
                    zorder=3)
        for _, r in g.loc[g.selected_role != ""].iterrows():
            if r.selected_role == "Principal gap maximum":
                ax.scatter(r.actual_strain_pct, r.delta_uncorrected_eV_per_C, marker="*", s=85,
                           facecolors=NAVY, edgecolors="white", linewidths=.45, zorder=6)
                label = f"{r.path_gap_eV:.3f} eV gap"
                offset = (-42, 14) if system == "sheet" else ((-57, 15) if orient == "armchair" else (3, 12))
                ax.annotate(label, (r.actual_strain_pct, r.delta_uncorrected_eV_per_C), xytext=offset,
                            textcoords="offset points", fontsize=6.5, color=NAVY)
            elif r.magnitude_pct == 20:
                ax.scatter(r.actual_strain_pct, r.delta_uncorrected_eV_per_C, marker="s", s=29,
                           facecolors="white", edgecolors=NAVY, linewidths=1.0, zorder=6)
                ax.annotate("Ovalized" if system == "nanotubes" else "Buckled",
                            (r.actual_strain_pct, r.delta_uncorrected_eV_per_C), xytext=(6, 9),
                            textcoords="offset points", fontsize=6.5, color=NAVY)
        if system == "ribbons" and orient == "zigzag":
            ax.text(.98, .82, "Open/dashed:\nprovisional zero reference", transform=ax.transAxes,
                    ha="right", va="top", fontsize=6.1, color=GRAY)
        ax.set_title(f"({chr(97+panel)})  {title}", loc="left", pad=7,
                     fontsize=TITLE_SIZE, fontweight="normal", color="black")
        ax.axhline(0, color="#BCC5CF", linewidth=.65, linestyle="--", zorder=1)
        ax.grid(False)
        ax.set_facecolor("white")
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(FRAME_WIDTH)
            spine.set_color("#26323B")
        ax.tick_params(axis="both", which="major", direction="in",
                       top=True, right=True, length=TICK_LENGTH, width=TICK_WIDTH, pad=3)
        ax.set_xlim(-22, 22)
        ax.set_xticks([-20, -10, 0, 10, 20])
        ax.margins(y=.18)
        if panel >= 3:
            ax.set_xlabel("Strain (%)")
        if panel % 3 == 0:
            ax.set_ylabel(r"$[E(\varepsilon)-E(0)]/N_{\mathrm{C}}$ (eV)")
    handles = [Line2D([], [], color=COLORS["compression"], lw=1.6, marker="o", markersize=3, label="Compression"),
               Line2D([], [], color=COLORS["strain"], lw=1.6, marker="o", markersize=3, label="Tension"),
               Line2D([], [], color=NAVY, lw=0, marker="*", markersize=8, label="Principal gap maximum"),
               Line2D([], [], color=NAVY, lw=0, marker="s", markerfacecolor="white", markersize=5, label="Reshaped endpoint")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .003), ncol=4, frameon=False,
               fontsize=7, handletextpad=.5, columnspacing=1.2)
    fig.subplots_adjust(left=.10, right=.985, top=.94, bottom=.16,
                        wspace=PANEL_GAP_X, hspace=PANEL_GAP_Y)
    for ext in ("pdf", "png", "jpg"):
        options = {"format": ext, "facecolor": "white", "bbox_inches": "tight"}
        if ext != "pdf":
            options["dpi"] = EXPORT_DPI
        if ext == "jpg":
            options["pil_kwargs"] = {"quality": 95, "subsampling": 0}
        fig.savefig(FIGURES / f"deformation_energy_sweeps.{ext}", **options)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="Extract source logs; omit for standalone cached regeneration")
    args = parser.parse_args()
    DATA.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    cache = make_cache(args.repo.resolve()) if args.repo else json.loads(gzip.decompress(CACHE.read_bytes()))
    frame = derive(cache)
    frame.to_csv(DATA / "deformation_energy_summary.csv", index=False, float_format="%.17g")
    summaries(frame, cache)
    plot_sweeps(frame)
    print(frame.loc[frame.selected_role != "", ["series", "magnitude_pct", "actual_strain_pct", "delta_uncorrected_eV_per_C", "signed_path_gap_eV", "actual_smearing_width_eV", "relative_smoothing_shift_meV_per_C"]].to_string(index=False))
    print(f"Validated {len(frame)} states; max canonical disagreement: {frame.canonical_energy_difference_eV.abs().max():.3g} eV")


if __name__ == "__main__":
    main()
