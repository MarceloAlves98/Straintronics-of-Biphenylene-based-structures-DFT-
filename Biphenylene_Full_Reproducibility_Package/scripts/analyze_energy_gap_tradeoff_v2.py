#!/usr/bin/env python3
"""Discrete archived energy--gap comparisons; no interpolation or new DFT.

Run from any working directory. Input CSVs are the independently audited
production-band and deformation-energy tables bundled with the project.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
PRINCIPAL = {
    "sheet/x/strain": ("Sheet x tension", "#216C91"),
    "ribbons/armchair/strain": ("Armchair ribbon tension", "#B85E2F"),
    "ribbons/zigzag/compression": ("Zigzag ribbon compression", "#238370"),
}
THRESHOLDS = (0.05, 0.10, 0.20)
EPS = 1e-10


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bool_column(frame, col):
    return frame[col].astype(str).str.lower().eq("true")


def nondominated(frame):
    """Minimise cost and maximise positive sampled gap; retain exact ties."""
    cost = frame.delta_uncorrected_eV_per_C.to_numpy(float)
    gap = frame.signed_path_gap_eV.to_numpy(float)
    result = []
    for i in range(len(frame)):
        weak = (cost <= cost[i] + EPS) & (gap >= gap[i] - EPS)
        strict = (cost < cost[i] - EPS) | (gap > gap[i] + EPS)
        result.append(not np.any(weak & strict))
    return np.asarray(result, dtype=bool)


def thresholds(frame):
    records = []
    scopes = [(s, frame.loc[frame.series.eq(s)]) for s in PRINCIPAL]
    scopes.append(("pooled_three_principal_branches", frame))
    for scope, group in scopes:
        for threshold in THRESHOLDS:
            candidates = group.loc[group.signed_path_gap_eV >= threshold - EPS]
            row = {
                "comparison_scope": scope,
                "threshold_eV": threshold,
                "sampled_state_found": len(candidates) > 0,
                "eligible_state_count": len(candidates),
                "selection": "Minimum archived per-carbon cost among eligible discrete samples; no interpolation",
            }
            if len(candidates):
                chosen = candidates.sort_values(
                    ["delta_uncorrected_eV_per_C", "magnitude_pct", "path"]
                ).iloc[0]
                row.update(chosen.to_dict())
            records.append(row)
    return pd.DataFrame(records)


def make_figure(principal, figure_dir):
    FRAME_WIDTH = 1.15
    TICK_WIDTH = 1.05
    TICK_LENGTH = 4.0
    EXPORT_DPI = 600
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.labelsize": 8.5, "axes.titlesize": 8,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.spines.top": True, "axes.spines.right": True,
        "axes.linewidth": FRAME_WIDTH,
        "axes.edgecolor": "#26323B", "axes.labelcolor": "black",
        "text.color": "black", "xtick.color": "black", "ytick.color": "black",
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.width": TICK_WIDTH, "ytick.major.width": TICK_WIDTH,
        "xtick.major.size": TICK_LENGTH, "ytick.major.size": TICK_LENGTH,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white",
    })
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    for series, (label, color) in PRINCIPAL.items():
        g = principal.loc[principal.series.eq(series)].sort_values("magnitude_pct")
        x, y = g.delta_uncorrected_eV_per_C, g.path_gap_eV
        ax.plot(x, y, color=color, lw=1.1, alpha=.75, label=label, zorder=2)
        positive = g.signed_path_gap_eV > 0
        ax.scatter(x[~positive], y[~positive], s=20, facecolor="white",
                   edgecolor=color, linewidth=.8, zorder=3)
        ax.scatter(x[positive], y[positive], s=26, color=color,
                   edgecolor="white", linewidth=.45, zorder=4)
        front = g.pareto_positive_pooled
        ax.scatter(x[front], y[front], s=64, facecolor="none",
                   edgecolor="#202D38", linewidth=.9, zorder=5)
        peak = g.loc[g.signed_path_gap_eV.idxmax()]
        ax.scatter([peak.delta_uncorrected_eV_per_C], [peak.path_gap_eV],
                   marker="*", s=135, facecolor=color, edgecolor="white",
                   linewidth=.7, zorder=6)
        sign = "−" if peak["mode"] == "compression" else "+"
        off = (-10, 12) if "zigzag" in series else (9, 7)
        ax.annotate(f"{sign}{peak.magnitude_pct:.0f}%", 
                    (peak.delta_uncorrected_eV_per_C, peak.path_gap_eV),
                    xytext=off, textcoords="offset points", color=color,
                    fontsize=9, weight="bold",
                    ha="right" if "zigzag" in series else "left")
    ax.set(xlim=(-.009, .48), ylim=(-.014, .435),
           xlabel=r"Archived energy difference $\Delta e_{\mathrm{C}}$ (eV per carbon)",
           ylabel="Positive sampled path separation (eV)")
    ax.set_title("Discrete gap–cost comparison: nominal 0–14%", loc="left",
                 pad=7, fontsize=8, fontweight="normal", color="black")
    ax.set_facecolor("white")
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(FRAME_WIDTH)
        spine.set_color("#26323B")
    ax.tick_params(axis="both", which="major", direction="in",
                   top=True, right=True, length=TICK_LENGTH,
                   width=TICK_WIDTH, pad=3)
    ax.set_xticks(np.arange(0, .5, .1))
    ax.set_yticks(np.arange(0, .41, .1))
    branch_legend = ax.legend(loc="upper right", frameon=False, fontsize=8.3,
                              handlelength=2.1, borderaxespad=.35)
    ax.add_artist(branch_legend)
    symbols = [
        Line2D([], [], marker="o", color="none", markerfacecolor="none",
               markeredgecolor="#202D38", markersize=7,
               label="Positive-gap frontier"),
        Line2D([], [], marker="*", color="none", markerfacecolor="#56616C",
               markeredgecolor="white", markersize=10,
               label="Branch gap maximum"),
    ]
    ax.legend(handles=symbols, loc="upper right", bbox_to_anchor=(.98, .76),
              frameon=False, fontsize=7.6, handlelength=1.4,
              handletextpad=.45, labelspacing=.35, borderaxespad=.35)
    fig.text(.12, .035, "Overlapping bands are placed at zero. Lines connect archived samples only.",
             color="black", fontsize=8)
    fig.subplots_adjust(left=.12, right=.97, bottom=.19, top=.89)
    figure_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "jpg"):
        fig.savefig(figure_dir / f"energy_gap_tradeoff.{ext}", dpi=EXPORT_DPI)
    plt.close(fig)


def write_tex(table, path):
    lines = [
        "% Discrete thresholds within nominal 0--14%; no interpolated values.",
        "% Whole-cell branch-relative energy / N_C, including H in ribbons.",
        r"\begin{tabular}{lrrrrr}", r"\toprule",
        r"Branch & Target (eV) & Nominal (\%) & Actual (\%) & Gap (eV) & $\Delta e_{\mathrm C}$ (meV) \\",
        r"\midrule",
    ]
    for _, row in table.iterrows():
        scope = row.comparison_scope
        label = PRINCIPAL[scope][0] if scope in PRINCIPAL else "Three-branch minimum"
        if row.sampled_state_found:
            sign = -1 if row["mode"] == "compression" else 1
            lines.append(f"{label} & {row.threshold_eV:.2f} & {sign*row.magnitude_pct:+.0f} & "
                         f"{row.actual_strain_pct:+.4f} & {row.signed_path_gap_eV:.5f} & "
                         f"{1000*row.delta_uncorrected_eV_per_C:.3f}" + r" \\")
        else:
            lines.append(f"{label} & {row.threshold_eV:.2f} & \\multicolumn{{4}}{{c}}{{Not reached in sampled window}}" + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    path.write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data")
    ap.add_argument("--figure-dir", type=Path, default=ROOT / "figures")
    args = ap.parse_args()
    energy_path = args.data_dir / "deformation_energy_summary.csv"
    canonical_path = args.data_dir / "canonical_band_runs.csv"
    energy = pd.read_csv(energy_path)
    canonical = pd.read_csv(canonical_path)
    if energy.path.duplicated().any() or canonical.path.duplicated().any():
        raise ValueError("Production paths must be unique")
    if set(energy.path) != set(canonical.path) or len(energy) != 252:
        raise ValueError("Energy and canonical production inventories disagree")
    joined = energy.merge(canonical[["path", "signed_path_gap_eV", "actual_strain_pct"]],
                          on="path", suffixes=("", "_canonical"), validate="one_to_one")
    gap_error = float(np.max(abs(joined.signed_path_gap_eV - joined.signed_path_gap_eV_canonical)))
    strain_error = float(np.max(abs(joined.actual_strain_pct - joined.actual_strain_pct_canonical)))
    if gap_error > 1e-12 or strain_error > 1e-10:
        raise ValueError("Energy-table gap/strain values do not reproduce canonical values")
    energy["branch_label"] = energy.series.map({k: v[0] for k, v in PRINCIPAL.items()})
    energy["principal_branch"] = energy.series.isin(PRINCIPAL)
    energy["principal_window_0to14"] = energy.principal_branch & energy.magnitude_pct.between(0, 14)
    energy["provisional_geometry_or_reference"] = (
        bool_column(energy, "precursor_geometry_provisional") |
        bool_column(energy, "reference_geometry_provisional")
    )
    # Explicit descriptive screening thresholds, not inferred phase boundaries.
    energy["large_shape_change_screen"] = (
        energy.carbon_out_of_plane_rms_A.ge(.1) | energy.tube_pca_ovality.ge(.1)
    )
    energy["reference_graph_distance_screen"] = (
        energy.n_new_cc_contacts_lt1p85A.gt(0) |
        energy.n_reference_cc_edges_gt1p85A.gt(0)
    )
    energy["principal_comparison_eligible"] = (
        energy.principal_window_0to14 & ~energy.provisional_geometry_or_reference &
        ~energy.large_shape_change_screen & ~energy.reference_graph_distance_screen &
        bool_column(energy, "scf_converged") & bool_column(energy, "normal_termination")
    )
    energy["positive_sampled_gap"] = energy.signed_path_gap_eV.gt(0)
    energy["pareto_positive_pooled"] = False
    energy["pareto_positive_within_branch"] = False
    eligible = energy.loc[energy.principal_comparison_eligible & energy.positive_sampled_gap]
    energy.loc[eligible.index, "pareto_positive_pooled"] = nondominated(eligible)
    for _, group in eligible.groupby("series"):
        energy.loc[group.index, "pareto_positive_within_branch"] = nondominated(group)
    principal = energy.loc[energy.principal_comparison_eligible].copy()
    if len(principal) != 45:
        raise ValueError("Expected all 45 principal-window samples to pass stated audit screens")
    selected = thresholds(principal)
    peak_rows = principal.loc[principal.groupby("series").signed_path_gap_eV.idxmax()].copy()
    for name, frame in {
        "states": energy,
        "principal_0to14": principal,
        "thresholds": selected,
        "pareto": energy.loc[energy.pareto_positive_pooled],
        "branch_maxima": peak_rows,
    }.items():
        frame.to_csv(args.data_dir / f"energy_gap_{name}.csv", index=False, float_format="%.17g")
    write_tex(selected, args.data_dir / "energy_gap_threshold_table.tex")
    make_figure(principal, args.figure_dir)
    metadata = {
        "source_files": {p.name: sha256(p) for p in (energy_path, canonical_path)},
        "definitions": {
            "energy": "(Whole-cell HSE06 uncorrected energy minus same loading-branch zero energy)/N_C. Ribbon numerator includes hydrogen.",
            "gap": "Signed canonical fixed-index separation, positive for a gap on the declared sampled path. Plot clips overlaps to zero; comparisons use signed values.",
            "window": "Only sheet/x/strain, ribbons/armchair/strain, ribbons/zigzag/compression, nominal magnitudes 0 through 14 inclusive.",
            "eligibility": "Within principal window, final SCF and normal completion true, no provisional geometry/reference, and neither descriptive shape nor reference-graph distance screen triggered. All 45 principal states pass; passing is not a stability certificate.",
            "large_shape_change_screen": "Carbon periodic-plane RMS >=0.10 Angstrom or tube PCA ovality >=0.10. Descriptive screening thresholds only, not critical distortion thresholds.",
            "reference_graph_distance_screen": "Any new C-C contact below1.85 Angstrom or any tracked reference C-C edge above1.85 Angstrom; not proof of bond formation/breakage.",
            "threshold": "Minimum recorded energy cost among eligible discrete samples whose signed gap >= target; no interpolation. Exact cost ties choose lowest nominal magnitude then source path.",
            "pareto": "Positive-gap eligible samples only. Minimise energy cost and maximise signed sampled gap; no other sample may be no worse in both and strictly better in one. Exact ties retained. Comparison tolerance1e-10 in eV/C and eV is numerical roundoff, not uncertainty.",
            "cross_model_scope": "Descriptive costs of these fixed models relative to their own branch references, with differing dimensionality/composition/geometry routes/numerical settings. Not relative thermodynamic stability, activation barriers, device switching energies or a universal family ranking.",
            "smearing": "Actual numerical Gaussian widths are retained. The audit of printed energy conventions is not a fixed-width SCF convergence test.",
            "full_sweep": "All252 states retained with flags as diagnostics; no global0--20 stability Pareto frontier is claimed.",
        },
        "validation": {
            "production_rows": len(energy), "principal_eligible_rows": len(principal),
            "canonical_max_gap_error_eV": gap_error,
            "canonical_max_strain_error_pct": strain_error,
            "threshold_rows": len(selected),
            "pooled_positive_pareto_rows": int(energy.pareto_positive_pooled.sum()),
            "principal_max_gap_matches": {
                r.series: {"nominal_magnitude_pct": int(r.magnitude_pct),
                           "signed_path_gap_eV": r.signed_path_gap_eV}
                for _, r in peak_rows.iterrows()
            },
            "full_sweep_provisional_rows": int(energy.provisional_geometry_or_reference.sum()),
            "full_sweep_large_shape_screen_rows": int(energy.large_shape_change_screen.sum()),
            "full_sweep_reference_graph_screen_rows": int(energy.reference_graph_distance_screen.sum()),
        },
    }
    (args.data_dir / "energy_gap_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata["validation"], indent=2))
    display = ["comparison_scope", "threshold_eV", "sampled_state_found", "series", "magnitude_pct", "actual_strain_pct", "signed_path_gap_eV", "delta_uncorrected_eV_per_C"]
    print(selected[display].to_string(index=False))


if __name__ == "__main__":
    main()
