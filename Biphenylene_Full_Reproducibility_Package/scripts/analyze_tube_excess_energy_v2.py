#!/usr/bin/env python3
"""Matched-level zero-strain tube excess energies from six archived relaxations.

Initial extraction: python scripts/analyze_tube_excess_energy.py --repo ../repo
Standalone regeneration: python scripts/analyze_tube_excess_energy.py

The cache contains exact energy strings, source line numbers and hashes,
executed controls, final log geometries, and restart geometries. The analysis
compares each C48 tube to eight C6 sheet cells at the same functional and light
species settings. It does not subtract mixed-basis production energies, assume
pure curvature, or infer a universal chirality preference/bending rigidity.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data"
CACHE = DATA / "tube_excess_source_cache.json.gz"
FIGURES = BASE / "figures"
NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
MODELS = {"sheet": "AIMS-run/strain/Strain-x/0.0%",
          "armchair": "AIMS-run/nanotubes/armchair/strain/0.0%",
          "zigzag": "AIMS-run/nanotubes/zigzag/strain/0.0%"}
STAGES = {"PBE-light": "input_files_pbe_light", "HSE06-light": "input_files_HSE06_light"}


def sha(value):
    return hashlib.sha256(value.encode() if isinstance(value, str) else value).hexdigest()


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def number(s):
    return float(s.replace("D", "E").replace("d", "e"))


def last(pattern, text):
    matches = list(re.finditer(pattern, text, re.MULTILINE))
    if not matches:
        raise ValueError(f"Required source record absent: {pattern}")
    m = matches[-1]
    return {"value": m.group(1), "line": text[:m.start()].count("\n") + 1, "text": m.group(0).strip()}


def geometry(text):
    cells, frac, cart, species_frac, species_cart = [], [], [], [], []
    fixed, current_vector = [], None
    for line in text.splitlines():
        t = line.split("#", 1)[0].split()
        if not t:
            continue
        if t[0] == "lattice_vector":
            cells.append(list(map(float, t[1:4])))
            fixed.append(False)
            current_vector = len(cells) - 1
        elif t[0] == "constrain_relaxation" and current_vector is not None:
            fixed[current_vector] = t[1] == ".true."
        elif t[0] in ("atom", "atom_frac"):
            target, names = (cart, species_cart) if t[0] == "atom" else (frac, species_frac)
            target.append(list(map(float, t[1:4])))
            names.append(t[4])
            current_vector = None
    cell = np.asarray(cells)
    assert cell.shape == (3, 3)
    if frac:
        fractions = np.asarray(frac)
        names = species_frac
        positions = fractions @ cell
        error = np.max(np.abs(np.asarray(cart) - positions)) if cart else 0.
    else:
        positions = np.asarray(cart)
        fractions = positions @ np.linalg.inv(cell)
        names = species_cart
        error = 0.
    return {"cell": cell, "fractional": fractions, "cartesian": positions,
            "species": names, "fixed_lattice_vectors": fixed,
            "printed_cartesian_fractional_max_difference_A": error}


def extract(repo, model, level, stage):
    relpath = f"{MODELS[model]}/{stage}/input_files"
    directory = repo / relpath
    raw = (directory / "aims.out").read_bytes()
    text = raw.decode(errors="replace")
    lines = text.splitlines()
    fields = {}
    for key, label in [("uncorrected", "Total energy uncorrected"), ("corrected", "Total energy corrected"), ("free", "Electronic free energy")]:
        fields[key] = last(r"^\s*\| " + label + r"\s*:\s*(" + NUM + r")\s+eV.*$", text)
    assert fields["uncorrected"]["line"] + 1 == fields["corrected"]["line"]
    assert fields["corrected"]["line"] + 1 == fields["free"]["line"]
    end_summary = last(r"^\s*\| Total energy of the DFT / Hartree-Fock s.c.f. calculation\s*:\s*(" + NUM + r") eV.*$", text)
    corrected_summary = last(r"^\s*\| Final zero-broadening corrected energy \(caution - metals only\)\s*:\s*(" + NUM + r") eV.*$", text)
    summary_difference = number(end_summary["value"]) - number(fields["uncorrected"]["value"])
    assert abs(summary_difference) < 1e-8
    assert abs(number(corrected_summary["value"]) - number(fields["corrected"]["value"])) < 1e-8
    initial = last(r"^.*Defaulting to Gaussian broadening, width\s*=\s*(" + NUM + r") eV\..*$", text)
    widths = [{**initial, "event": "default", "width_eV": number(initial["value"])}]
    for m in re.finditer(r"^.*Adjusted the occupation broadening width.*New value:\s*(" + NUM + r") eV\..*$", text, re.MULTILINE):
        widths.append({"value": m.group(1), "line": text[:m.start()].count("\n") + 1,
                       "text": m.group(0).strip(), "event": "automatic adjustment", "width_eV": number(m.group(1))})
    widths.sort(key=lambda w: w["line"])
    assert widths[-1]["line"] < fields["uncorrected"]["line"]
    start = next(i for i, s in enumerate(lines) if "Parsing control.in (first pass" in s)
    start = next(i for i in range(start + 1, len(lines)) if re.fullmatch(r"\s*-{20,}\s*", lines[i])) + 1
    stop = next(i for i in range(start, len(lines)) if "Completed first pass over input file control.in" in lines[i]) - 1
    control = "\n".join(lines[start:stop]) + "\n"
    active = [" ".join(s.split("#", 1)[0].split()) for s in control.splitlines()]
    active = [s for s in active if s and not re.fullmatch(r"-+", s)]
    si = next(i for i, s in enumerate(active) if s.startswith("species "))
    settings = {s.split()[0]: " ".join(s.split()[1:]) for s in active[:si] if s.split()[0] != "output"}
    final_start = max(i for i, s in enumerate(lines) if "Final atomic structure:" in s)
    final_stop = next(i for i in range(final_start + 2, len(lines)) if re.fullmatch(r"\s*-{20,}\s*", lines[i]))
    final_text = "\n".join(lines[final_start:final_stop]) + "\n"
    assert fields["free"]["line"] < final_start + 1 < end_summary["line"]
    convergence = last(r"^\s*(Present geometry is converged\.).*$", text)
    assert convergence["line"] < final_start + 1
    force = last(r"^\s*Maximum force component is\s*(" + NUM + r") eV/A\..*$", text)
    spin_channels = last(r"^\s*\| Number of spin channels\s*:\s*(\d+).*$", text)
    assert int(spin_channels["value"]) == 1
    rho = last(r"^.*FHI-aims chose sc_accuracy_rho\s*=\s*(" + NUM + r")\s*\..*$", text)
    last_rho = last(r"^\s*\| Change of charge density\s*:\s*(" + NUM + r").*$", text)
    last_delta_energy = last(r"^\s*\| Change of total energy\s*:\s*(" + NUM + r") eV.*$", text)
    assert number(force["value"]) <= 0.005
    restart_raw = (directory / "geometry.in.next_step").read_bytes()
    restart = restart_raw.decode()
    log_geom, file_geom = geometry(final_text), geometry(restart)
    assert log_geom["species"] == file_geom["species"]
    max_cell = np.max(np.abs(log_geom["cell"] - file_geom["cell"]))
    max_frac = np.max(np.abs(log_geom["fractional"] - file_geom["fractional"]))
    assert max_cell < 1e-10 and max_frac < 1e-10
    assert log_geom["printed_cartesian_fractional_max_difference_A"] < 1e-6
    uuid = re.search(r"^\s*aims_uuid\s*:\s*(\S+)", text, re.MULTILINE).group(1)
    restart_uuid = re.search(r"aims_uuid\s*:\s*(\S+)", restart).group(1)
    assert uuid == restart_uuid
    assert "Have a nice day." in text and "Self-consistency cycle converged." in text
    return {"model": model, "level": level, "path": relpath, "aims_sha256": sha(raw), "aims_uuid": uuid,
            "energy_records": fields, "final_energy_summary": end_summary, "final_corrected_energy_summary": corrected_summary,
            "end_summary_minus_compact_energy_eV": summary_difference,
            "broadening_history": widths, "smearing_scheme": "Gaussian", "actual_width_eV": widths[-1]["width_eV"],
            "executed_control": control, "active_global_settings": settings,
            "species_settings": active[si:], "species_sha256": sha("\n".join(active[si:])),
            "final_max_force_component": force, "geometry_convergence_record": convergence,
            "spin_channels": spin_channels, "default_density_criterion": rho, "last_density_residual": last_rho, "last_scf_energy_change": last_delta_energy,
            "normal_termination": True, "scf_converged": True, "geometry_converged": True,
            "final_log_geometry": final_text, "final_log_geometry_first_line": final_start + 1,
            "restart_geometry": restart, "restart_sha256": sha(restart_raw),
            "geometry_cell_max_difference_A": max_cell, "geometry_fractional_max_difference": max_frac,
            "printed_cartesian_fractional_max_difference_A": log_geom["printed_cartesian_fractional_max_difference_A"]}


def compact_coordinates(g, model):
    """Unwrap the vacuum directions by cutting their largest empty interval."""
    frac = g["fractional"].copy()
    nonperiodic = [2] if model == "sheet" else [0, 1]
    gaps = []
    for axis in nonperiodic:
        u = frac[:, axis] % 1
        v = np.sort(u)
        distances = np.diff(np.r_[v, v[0] + 1])
        cut = (np.argmax(distances) + 1) % len(v)
        origin = v[cut]
        frac[:, axis] = (u - origin) % 1 + origin
        gaps.append(float(np.max(distances)))
    return frac @ g["cell"], min(gaps)


def geometry_metrics(record):
    g = geometry(record["restart_geometry"])
    model = record["model"]
    xyz, vacuum_gap_frac = compact_coordinates(g, model)
    cell = g["cell"]
    assert set(g["species"]) == {"C"}
    n = len(xyz)
    assert n == (6 if model == "sheet" else 48)
    periodic = [0, 1] if model == "sheet" else [2]
    shifts = list(itertools.product(*[[-1, 0, 1] if a in periodic else [0] for a in range(3)]))
    edges, lengths, excluded = [], [], []
    degree = np.zeros(n, int)
    for i in range(n):
        for j in range(n):
            for shift in shifts:
                if i == j and shift == (0, 0, 0):
                    continue
                # One canonical representative of each undirected periodic edge.
                if (i, j, shift) > (j, i, tuple(-v for v in shift)):
                    continue
                distance = np.linalg.norm(xyz[j] + np.asarray(shift) @ cell - xyz[i])
                if distance < 1.80:
                    edges.append([i, j, *shift])
                    lengths.append(distance)
                    degree[i] += 1
                    degree[j] += 1
                else:
                    excluded.append(distance)
    lengths = np.asarray(lengths)
    assert len(lengths) == (9 if model == "sheet" else 72)
    assert np.all(degree == 3)
    assert lengths.max() < 1.60 and min(excluded) > 2.0
    metrics = {"nC": n, "n_cc_edges": len(lengths), "all_carbon_degree_three": True,
               "cc_mean_A": lengths.mean(), "cc_std_A": lengths.std(ddof=0),
               "cc_CV_pct": 100 * lengths.std(ddof=0) / lengths.mean(),
               "cc_min_A": lengths.min(), "cc_max_A": lengths.max(),
               "minimum_excluded_cc_distance_A": min(excluded),
               "minimum_nonperiodic_empty_fractional_gap": vacuum_gap_frac,
               "fixed_lattice_vectors": ";".join(str(i + 1) for i, v in enumerate(g["fixed_lattice_vectors"]) if v),
               "lattice_1_A": np.linalg.norm(cell[0]), "lattice_2_A": np.linalg.norm(cell[1]), "lattice_3_A": np.linalg.norm(cell[2])}
    if model != "sheet":
        axis = cell[2] / np.linalg.norm(cell[2])
        centered = xyz - xyz.mean(axis=0)
        projected = centered - np.outer(centered @ axis, axis)
        radii = np.linalg.norm(projected, axis=1)
        values = np.linalg.eigvalsh(projected.T @ projected / n)[-2:]
        b, a = np.sqrt(2 * values)
        metrics.update({"tube_mean_radius_A": radii.mean(), "tube_radius_std_A": radii.std(ddof=0),
                        "tube_min_radius_A": radii.min(), "tube_max_radius_A": radii.max(),
                        "tube_pca_ovality": 2 * (a - b) / (a + b), "axial_period_A": np.linalg.norm(cell[2])})
    return clean(metrics), {"edges": edges, "lengths_A": lengths.tolist()}


def derive(cache):
    rows, edges = [], []
    for record in cache["records"]:
        metrics, bonds = geometry_metrics(record)
        row = {k: record[k] for k in ["model", "level", "path", "aims_sha256", "aims_uuid", "restart_sha256", "species_sha256", "actual_width_eV",
                                      "smearing_scheme", "normal_termination", "scf_converged", "geometry_converged",
                                      "geometry_cell_max_difference_A", "geometry_fractional_max_difference", "printed_cartesian_fractional_max_difference_A"]}
        row.update(metrics)
        row.update({"xc": record["active_global_settings"]["xc"], "k_grid": record["active_global_settings"]["k_grid"],
                    "relativistic": record["active_global_settings"]["relativistic"],
                    "hse_unit": record["active_global_settings"].get("hse_unit", "not applicable"),
                    "hybrid_xc_coeff": record["active_global_settings"].get("hybrid_xc_coeff", "not applicable"),
                    "spin_channels": int(record["spin_channels"]["value"]),
                    "default_density_criterion": number(record["default_density_criterion"]["value"]),
                    "last_density_residual": number(record["last_density_residual"]["value"]),
                    "last_scf_energy_change_eV": number(record["last_scf_energy_change"]["value"]),
                    "max_force_component_eV_A": number(record["final_max_force_component"]["value"]),
                    "final_log_geometry_first_line": record["final_log_geometry_first_line"]})
        for kind in ("uncorrected", "corrected", "free"):
            row[f"energy_{kind}_eV"] = number(record["energy_records"][kind]["value"])
            row[f"energy_{kind}_source_line"] = record["energy_records"][kind]["line"]
        row["smoothing_correction_eV"] = row["energy_corrected_eV"] - row["energy_uncorrected_eV"]
        row["midpoint_identity_residual_eV"] = row["energy_corrected_eV"] - (row["energy_uncorrected_eV"] + row["energy_free_eV"]) / 2
        assert abs(row["midpoint_identity_residual_eV"]) < 1e-9
        rows.append(row)
        for edge, length in zip(bonds["edges"], bonds["lengths_A"]):
            edges.append({"model": record["model"], "level": record["level"], "atom_i_1based": edge[0] + 1, "atom_j_1based": edge[1] + 1,
                          "image_1": edge[2], "image_2": edge[3], "image_3": edge[4], "length_A": length})
    states = pd.DataFrame(rows)
    assert states.species_sha256.nunique() == 1
    comparisons = []
    for level, group in states.groupby("level", sort=False):
        assert group.xc.nunique() == 1 and group.relativistic.nunique() == 1
        assert group.hse_unit.nunique() == 1 and group.hybrid_xc_coeff.nunique() == 1
        assert group.spin_channels.nunique() == 1
        assert group.actual_width_eV.nunique() == 1
        reference = group.loc[group.model == "sheet"].iloc[0]
        for _, tube in group.loc[group.model != "sheet"].iterrows():
            factor = tube.nC / reference.nC
            assert factor == 8
            result = {"level": level, "tube": tube.model, "tube_path": tube.path, "sheet_reference_path": reference.path,
                      "nC_tube": int(tube.nC), "nC_sheet": int(reference.nC), "sheet_multiplicity": int(factor),
                      "common_species_sha256": tube.species_sha256, "actual_width_eV": tube.actual_width_eV,
                      "tube_mean_radius_A": tube.tube_mean_radius_A, "tube_radius_std_A": tube.tube_radius_std_A,
                      "tube_cc_CV_pct": tube.cc_CV_pct, "sheet_cc_CV_pct": reference.cc_CV_pct,
                      "tube_cc_mean_A": tube.cc_mean_A, "sheet_cc_mean_A": reference.cc_mean_A,
                      "tube_axial_period_A": tube.axial_period_A,
                      "sheet_corresponding_period_A": reference.lattice_1_A if tube.model == "armchair" else reference.lattice_2_A}
            result["axial_period_relative_to_sheet_pct"] = 100 * (result["tube_axial_period_A"] / result["sheet_corresponding_period_A"] - 1)
            for kind in ("uncorrected", "corrected", "free"):
                result[f"excess_{kind}_eV_per_C"] = (tube[f"energy_{kind}_eV"] - factor * reference[f"energy_{kind}_eV"]) / tube.nC
            result["corrected_minus_uncorrected_meV_per_C"] = 1000 * (result["excess_corrected_eV_per_C"] - result["excess_uncorrected_eV_per_C"])
            result["free_minus_uncorrected_meV_per_C"] = 1000 * (result["excess_free_eV_per_C"] - result["excess_uncorrected_eV_per_C"])
            comparisons.append(result)
    return states, pd.DataFrame(comparisons), pd.DataFrame(edges)


def plot(summary):
    # Publication styling; adjust PANEL_GAP_X to change column separation.
    FRAME_WIDTH = 1.15
    TICK_WIDTH = 1.05
    TICK_LENGTH = 4.0
    PANEL_GAP_X = 0.18
    EXPORT_DPI = 600
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.labelsize": 8.5, "axes.titlesize": 8,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.spines.top": True, "axes.spines.right": True,
        "axes.linewidth": FRAME_WIDTH, "axes.edgecolor": "#26323B",
        "axes.labelcolor": "black", "text.color": "black",
        "xtick.color": "black", "ytick.color": "black",
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.width": TICK_WIDTH, "ytick.major.width": TICK_WIDTH,
        "xtick.major.size": TICK_LENGTH, "ytick.major.size": TICK_LENGTH,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    for panel, (ax, level) in enumerate(zip(axes, STAGES)):
        sub = summary.loc[summary.level == level].set_index("tube").loc[["armchair", "zigzag"]]
        vals = sub.excess_uncorrected_eV_per_C.to_numpy() * 1000
        bars = ax.bar([0, 1], vals, color=["#087F8C", "#C16C31"], width=.56, zorder=3)
        for i, (bar, (_, row)) in enumerate(zip(bars, sub.iterrows())):
            ax.text(i, vals[i] + 1.2, f"{vals[i]:.2f}", ha="center", va="bottom", fontsize=8, color="black")
            ax.text(i, 4, f"$R$ = {row.tube_mean_radius_A:.3f} Å\nCV = {row.tube_cc_CV_pct:.2f}%",
                    ha="center", va="bottom", fontsize=7, color="white")
        ax.set_title(f"({chr(97 + panel)}) {level}", loc="left", pad=7,
                     fontsize=8, fontweight="normal", color="black")
        ax.set_xticks([0, 1], ["Armchair tube", "Zigzag tube"])
        ax.set_ylim(0, 82)
        ax.set_yticks([0, 20, 40, 60, 80])
        ax.set_facecolor("white")
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(FRAME_WIDTH)
            spine.set_color("#26323B")
        ax.tick_params(axis="both", which="major", direction="in",
                       top=True, right=True, length=TICK_LENGTH,
                       width=TICK_WIDTH, pad=3)
    axes[0].set_ylabel("Static excess energy (meV/C)")
    fig.text(.5, .035,
             "Each tube is compared with eight C₆ sheet cells at the same functional and light species settings.",
             ha="center", fontsize=7, color="black")
    fig.subplots_adjust(left=.085, right=.985, bottom=.23, top=.86, wspace=PANEL_GAP_X)
    FIGURES.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "jpg"):
        fig.savefig(FIGURES / f"tube_excess_energy_v2.{ext}", dpi=EXPORT_DPI)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="Read the six raw logs; omit for cache-only regeneration")
    args = parser.parse_args()
    if args.repo:
        records = [extract(args.repo.resolve(), model, level, stage) for level, stage in STAGES.items() for model in MODELS]
        cache = {"schema_version": 1, "repository_commit": "9506c3207c1b332fb8adab2bf18742e1a0e05216", "records": records}
        with gzip.GzipFile(CACHE, "wb", mtime=0) as stream:
            stream.write(json.dumps(clean(cache), indent=2, allow_nan=False).encode())
    else:
        cache = json.loads(gzip.decompress(CACHE.read_bytes()))
    states, summary, edges = derive(cache)
    states.to_csv(DATA / "tube_excess_states.csv", index=False, float_format="%.17g")
    summary.to_csv(DATA / "tube_excess_summary.csv", index=False, float_format="%.17g")
    edges.to_csv(DATA / "tube_excess_bonds.csv", index=False, float_format="%.17g")
    validation = {"n_relaxations": len(states), "n_comparisons": len(summary), "all_geometry_converged": bool(states.geometry_converged.all()),
                  "all_scf_converged": bool(states.scf_converged.all()), "all_normal_termination": bool(states.normal_termination.all()),
                  "common_species_sha256": states.species_sha256.unique().tolist(),
                  "actual_gaussian_widths_eV": states.actual_width_eV.unique().tolist(),
                  "spin_channels": states.spin_channels.unique().tolist(),
                  "max_log_restart_cell_difference_A": states.geometry_cell_max_difference_A.max(),
                  "max_log_restart_fractional_difference": states.geometry_fractional_max_difference.max(),
                  "max_printed_cartesian_fractional_difference_A": states.printed_cartesian_fractional_max_difference_A.max(),
                  "maximum_final_force_component_eV_A": states.max_force_component_eV_A.max(),
                  "max_compact_vs_final_summary_energy_difference_eV": max(abs(r["end_summary_minus_compact_energy_eV"]) for r in cache["records"]),
                  "formula": "(E_tube - 8 * E_sheet) / 48, at matched functional and light species settings",
                  "radius_definition": "Mean carbon distance to centroidal axis parallel to the actual stage-final tube lattice vector; vacuum directions unwrapped before projection",
                  "bond_CV_definition": "100 * population standard deviation / mean of undirected C-C distances below 1.80 A with periodic images counted once; 9 sheet or 72 tube edges, degree 3",
                  "geometry_source": "Each stage's final printed fractional geometry equals its geometry.in.next_step exactly at archived precision; not the final production spectral geometry",
                  "caveats": ["This is a static same-composition excess energy relative to the separately relaxed sheet; it includes all structural relaxation and is not a pure curvature contribution.",
                              "Two tube orientations/radii do not establish a universal chirality preference or bending-rigidity scaling.",
                              "Common species settings do not establish basis, k-point or vacuum convergence; sheet and tube dimensionality require different k grids.",
                              "Corrected and electronic-free energies are smoothing-convention diagnostics, not validated physical zero-/finite-temperature free energies."]}
    (DATA / "tube_excess_validation.json").write_text(json.dumps(clean(validation), indent=2, allow_nan=False) + "\n")
    plot(summary)
    print(summary[["level", "tube", "excess_uncorrected_eV_per_C", "corrected_minus_uncorrected_meV_per_C", "tube_mean_radius_A", "tube_cc_CV_pct"]].to_string(index=False))
    print("All six final printed geometries match their restart geometries; all species settings identical.")


if __name__ == "__main__":
    main()
