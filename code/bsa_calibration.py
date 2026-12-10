"""Step 2 of the Tomocube BSA calibration: fit and dry-mass density.

Run after bsa_cells.py, from the repository folder:
    uv run python code/bsa_calibration.py

Idea (as in Odermatt et al. 2021, eLife, Fig. 1): BSA raises the RI of the
medium, so the RI difference between a cell and its medium falls linearly:
    delta_n = (dn/dc) x (C_cell - C_BSA)
- slope            = -(dn/dc) as the Tomocube measures it (effective dn/dc)
- x-intercept      = C_cell: the BSA concentration at which the cells would
                     disappear = the cells' dry-mass density, in BSA units,
                     without assuming any dn/dc value.
Assumption: the cells do not change with BSA (BSA does not enter the cells;
its osmotic effect on the cells is ignored).

The fit uses the median delta_n of each image (3 images per BSA
concentration).  95% confidence intervals: bootstrap over the images
(resampled within each concentration), 2,000 times.

Each cell's density is also estimated as  C_BSA + delta_n / (dn/dc)_eff,
which should be the same in every condition if the assumption holds.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Results folder: first argument, or the repository ("Data" and "Figures").
RESULTS = (Path(sys.argv[1]) if len(sys.argv) > 1
           else Path(__file__).resolve().parent.parent)
DATA = RESULTS / "Data"
FIGURES = RESULTS / "Figures"

MEASURE = "delta_n_line"       # main measure: middle-line profile (median over 1.6 µm across)
ALL_MEASURES = {"delta_n_volume": "middle plane, volume-weighted",
                "delta_n_area": "middle plane, mean over outline",
                "delta_n_core": "middle plane, >= 0.6 µm inside outline",
                "delta_n_line": "middle-line profile (median over 1.6 µm)"}
LITERATURE_DN_DC = 0.185       # mL/g, proteins (0.18-0.19)
ODERMATT_DENSITY = 282         # mg/mL, Odermatt et al. 2021 (WT, YE5S, 30 C)
N_BOOT = 2000
X_LIMITS = (-50, 350)       # x axis of the calibration graph (mg/mL)
COLORS = {0: "#4c72b0", 50: "#55a868", 100: "#dd8452", 181: "#c44e52"}


def fit(medians):
    """Linear fit of delta_n vs BSA: effective dn/dc (mL/g) and C_cell (mg/mL)."""
    slope, intercept = np.polyfit(medians["bsa_mg_ml"], medians["delta_n"], 1)
    dn_dc = -slope * 1000                 # per mg/mL -> mL/g
    return dn_dc, -intercept / slope, slope, intercept


def bootstrap(medians, rng):
    """95% CI of (dn/dc, C_cell): resample images within each concentration."""
    groups = [g for _, g in medians.groupby("bsa_mg_ml")]
    results = []
    for _ in range(N_BOOT):
        sample = pd.concat([g.sample(len(g), replace=True, random_state=rng) for g in groups])
        results.append(fit(sample)[:2])
    return np.percentile(results, [2.5, 97.5], axis=0)


def main():
    cells = pd.read_csv(DATA / "BSA_cells.csv")
    kept = cells[cells["tilted"] == False].copy()
    rng = np.random.default_rng(0)

    # Fit for every measure (the table), main measure for the figures.
    summary = []
    for column, label in ALL_MEASURES.items():
        medians = (kept.groupby(["bsa_mg_ml", "image"])[column].median()
                   .rename("delta_n").reset_index())
        dn_dc, c_cell, _, intercept = fit(medians)
        (dn_low, c_low), (dn_high, c_high) = bootstrap(medians, rng)
        summary.append({
            "measure": column, "description": label,
            "dn_dc_effective_mL_g": round(dn_dc, 4),
            "dn_dc_CI95": f"{dn_low:.4f}-{dn_high:.4f}",
            "cell_density_mg_mL": round(c_cell, 1),
            "cell_density_CI95": f"{c_low:.0f}-{c_high:.0f}",
            "delta_n_at_0_BSA": round(intercept, 5),
            "density_with_dn_dc_0.185_mg_mL": round(intercept / LITERATURE_DN_DC * 1000, 1),
            "measured_over_literature_dn_dc": round(dn_dc / LITERATURE_DN_DC, 3),
        })
    summary = pd.DataFrame(summary)
    summary.to_csv(DATA / "BSA_calibration_fit.csv", index=False)

    medians = (kept.groupby(["bsa_mg_ml", "image"])[MEASURE].median()
               .rename("delta_n").reset_index())
    medians.to_csv(DATA / "BSA_image_medians.csv", index=False)
    dn_dc, c_cell, slope, intercept = fit(medians)
    main_row = summary.set_index("measure").loc[MEASURE]

    # Density of each cell, using the effective dn/dc.
    kept["density_mg_mL"] = kept["bsa_mg_ml"] + kept[MEASURE] / dn_dc * 1000
    kept.to_csv(DATA / "BSA_cells_kept_with_density.csv", index=False)
    per_condition = kept.groupby("bsa_mg_ml").agg(
        cells=("cell", "size"), images=("image", "nunique"),
        median_delta_n=(MEASURE, "median"),
        median_density_mg_mL=("density_mg_mL", "median"),
        median_volume_um3=("volume_um3", "median"),
        median_length_um=("length_um", "median"),
        median_width_um=("width_um", "median")).round(4)
    per_condition.to_csv(DATA / "BSA_per_condition.csv")

    # ---- Figure 1: calibration
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    jitter = np.random.default_rng(1)
    for bsa, group in kept.groupby("bsa_mg_ml"):
        ax.scatter(bsa + jitter.uniform(-6, 6, len(group)), group[MEASURE], s=4,
                   color=COLORS[bsa], alpha=0.25, linewidths=0)
    ax.scatter(medians["bsa_mg_ml"], medians["delta_n"], s=25, color="k", zorder=3,
               label="median of each image")
    x = np.linspace(X_LIMITS[0], X_LIMITS[1], 100)
    # 95% confidence band of the fit: bootstrap over the images (as for the CIs).
    groups = [g for _, g in medians.groupby("bsa_mg_ml")]
    boot_rng = np.random.default_rng(0)
    lines = []
    for _ in range(N_BOOT):
        sample = pd.concat([g.sample(len(g), replace=True, random_state=boot_rng)
                            for g in groups])
        _, _, s, i = fit(sample)
        lines.append(i + s * x)
    low, high = np.percentile(lines, [2.5, 97.5], axis=0)
    ax.fill_between(x, low, high, color="k", alpha=0.15, linewidth=0,
                    label="95% CI of the fit")
    ax.plot(x, intercept + slope * x, color="k", lw=1.2,
            label=f"fit: dn/dc = {dn_dc:.3f} mL/g\n"
                  f"x-intercept = {c_cell:.0f} mg/mL ({main_row['cell_density_CI95']})")
    ax.axhline(0, color="0.7", lw=0.8)
    ax.axvline(ODERMATT_DENSITY, color="tab:purple", ls="--", lw=0.8,
               label=f"Odermatt et al. 2021: {ODERMATT_DENSITY} mg/mL")
    ax.set_xlim(X_LIMITS)
    ax.set_xlabel("BSA in medium (mg/mL)")
    ax.set_ylabel("Δn = n(cell) − n(medium)")
    ax.set_ylim(-0.005, np.percentile(kept[MEASURE], 99.5) * 1.1)
    ax.set_title(f"Tomocube BSA calibration, N = {len(kept)} cells", loc="left", fontsize=9)
    ax.legend(fontsize=6, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIGURES / "BSA_calibration.pdf")
    fig.savefig(FIGURES / "BSA_calibration.png", dpi=200)
    plt.close(fig)

    # ---- Figure 2: cell density in each condition (should be flat)
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    conditions = sorted(kept["bsa_mg_ml"].unique())
    data = [kept.loc[kept["bsa_mg_ml"] == b, "density_mg_mL"] for b in conditions]
    ax.boxplot(data, positions=range(len(conditions)), widths=0.5, showfliers=False,
               medianprops={"color": "k"})
    for i, (bsa, values) in enumerate(zip(conditions, data)):
        ax.scatter(i + jitter.uniform(-0.18, 0.18, len(values)), values, s=4,
                   color=COLORS[bsa], alpha=0.4, linewidths=0)
    ax.axhline(c_cell, color="k", ls="--", lw=0.8, label="x-intercept of the fit")
    ax.axhline(ODERMATT_DENSITY, color="tab:purple", ls="--", lw=0.8,
               label="Odermatt et al. 2021")
    ax.set_xticks(range(len(conditions)), [str(b) for b in conditions])
    ax.set_xlabel("BSA in medium (mg/mL)")
    ax.set_ylabel("Dry-mass density (mg/mL)")
    ax.set_title(f"Cells, dn/dc = {dn_dc:.3f} mL/g (measured)", loc="left", fontsize=9)
    ax.legend(fontsize=6, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIGURES / "BSA_cell_density.pdf")
    fig.savefig(FIGURES / "BSA_cell_density.png", dpi=200)
    plt.close(fig)

    # ---- Figure 3: mean RI profile along the normalized cell length
    profiles = pd.read_csv(DATA / "BSA_profiles.csv")
    profiles = profiles[profiles["tilted"] == False].copy()
    key = ["image", "cell"]
    profiles["norm_length"] = (profiles["distance_um"]
                               / profiles.groupby(key)["distance_um"].transform("max"))
    medium = kept.set_index(key)["n_medium"]
    profiles["delta_n"] = profiles["RI"] - medium.reindex(
        pd.MultiIndex.from_frame(profiles[key])).to_numpy()
    grid = np.linspace(0, 1, 50)
    fig, ax = plt.subplots(figsize=(3.6, 2.8))
    for bsa, group in profiles.groupby("bsa_mg_ml"):
        curves = np.array([np.interp(grid, c["norm_length"], c["delta_n"])
                           for _, c in group.groupby(key)])
        ax.plot(grid, np.median(curves, axis=0), color=COLORS[bsa], lw=1.5,
                label=f"{bsa} mg/mL (N={len(curves)})")
    ax.axhline(0, color="0.7", lw=0.8)
    ax.set_xlabel("Normalized cell length")
    ax.set_ylabel("Δn along the middle line")
    ax.set_title("Median profile, middle plane of each cell", loc="left", fontsize=9)
    ax.set_ylim(-0.009, None)
    ax.legend(fontsize=6, frameon=False, title="BSA", title_fontsize=7,
              loc="lower center", ncol=2)
    fig.tight_layout()
    fig.savefig(FIGURES / "BSA_profiles.pdf")
    fig.savefig(FIGURES / "BSA_profiles.png", dpi=200)
    plt.close(fig)

    pd.set_option("display.width", 200)
    print(summary[["measure", "dn_dc_effective_mL_g", "dn_dc_CI95", "cell_density_mg_mL",
                   "cell_density_CI95", "density_with_dn_dc_0.185_mg_mL"]].to_string(index=False))
    print()
    print(per_condition.to_string())


if __name__ == "__main__":
    main()
