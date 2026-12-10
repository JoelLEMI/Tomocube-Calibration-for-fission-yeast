# Tomocube calibration for fission yeast

Calibration of refractive-index (RI) measurements from a Tomocube holotomographic microscope with
bovine serum albumin (BSA), to obtain the dry-mass density of fission yeast cells.

**Idea** (as in Odermatt et al. 2021, *eLife* 10:e64901, Fig. 1): adding BSA to the medium raises its RI,
so the RI difference between a cell and its medium falls linearly with the BSA concentration:

Δn = (dn/dc) × (C_cell − C_BSA)

- the **slope** gives the dn/dc that the Tomocube actually measures (its effective dn/dc);
- the **x-intercept** gives the cells' dry-mass density C_cell (the BSA concentration at which cells
  would disappear), without assuming any dn/dc value.

## Experiment

- *S. pombe* wild type (972), grown in YES at 25 °C, exponential phase; glass-bottom ibidi chamber.
- Tomocube holotomography. Medium-RI setting 1.333.
- YES + BSA at 0, 50, 100 and 181 mg/mL; 3 fields of view each (images 1–3, 4–6, 7–9, 10–12).
- HT3D stacks: 78 slices of 1058 × 1058 pixels, 0.155 µm pixels, 0.801 µm z step, values = RI × 10,000.

## Repository layout

| Folder | Content |
|---|---|
| `code/` | `bsa_cells.py` (step 1), `bsa_calibration.py` (step 2), `tomocube_tools.py` (shared functions) |
| `Data/` | Result tables (CSV) and the cell label image of each field (`labels/`) |
| `Figures/` | Calibration figures (PDF and PNG) and the segmentation of each field (`segmentation/`) |
| `Images/` | One example HT3D stack: image 1 (0 mg/mL BSA), slices 28–47 of 78 (the full stacks are 167 MB each, too large for GitHub) |

## How to run

Install [uv](https://docs.astral.sh/uv/), then from the repository folder:

```bash
uv sync                                   # installs Python packages (Cellpose, scikit-image, ...)
uv run python code/bsa_cells.py           # step 1 on the images in Images/
uv run python code/bsa_calibration.py     # step 2: fit and figures (needs all 4 BSA concentrations)
```

Step 1 on another image folder, with results in another folder:

```bash
uv run python code/bsa_cells.py "/path/to/tiffs" "/path/to/results"
```

The results in `Data/` and `Figures/` come from the full data set (12 stacks). Running step 1 on the
example image alone gives the same values for image 1 as the full run.

## Method

1. **Segmentation**: Cellpose 3 (`yeast_PhC_cp3`, inverted image, cell diameter 6.5 µm, 2,000
   iterations) on the maximum projection of the field's brightest HT3D slice ± 2 slices. Cells within
   0.5 µm of the image edge, or sharing ≥ 1.5 µm of border with such cells, are removed.
2. **Shape filter**: length 5.5–25 µm, width 3–6 µm, solidity ≥ 0.92, length/width ≥ 1.4, and no
   corner sharper than 120° along the outline (cells cut in two by the segmentation).
3. **Middle line, length, width, volume**: 50 points between the two tips; volume = truncated cones
   between cross-sections + two spherical caps.
4. **Tilt filter**: height of the cell along its middle line in HT3D (center of the upper half of the
   axial RI profile), straight-line fit; cells whose ends differ by more than 1.5 µm are excluded.
5. **Middle plane of each cell**: the HT3D slice with the highest mean RI inside the cell outline.
   Δn = RI(cell) − RI(medium), with the medium = median RI of pixels more than 2 µm from any object
   in the same slice (all segmented cells, edge cells included, and every bright pixel of the MIP,
   so that missed cells and debris are not counted as medium). Four measures: volume-weighted mean (rod model, main measure), mean over the
   outline, mean ≥ 0.6 µm inside the outline, and mean of the middle-line profile (median over
   1.6 µm across the line).
6. **Calibration**: linear fit of the median Δn of each image against the BSA concentration.
   95% confidence intervals by bootstrap over the images (resampled within each concentration,
   2,000 times).

## Results

733 cells kept (157–207 per BSA concentration).

| Measure | Effective dn/dc (mL/g) | Cell dry-mass density (mg/mL) | Density if dn/dc = 0.185 |
|---|---|---|---|
| **Middle plane, volume-weighted** | **0.083** (0.081–0.085) | **304** (299–309) | 136 |
| Middle plane, mean over outline | 0.077 | 316 | 131 |
| Middle plane, ≥ 0.6 µm inside outline | 0.090 | 290 | 141 |
| Middle-line profile | 0.089 | 282 | 135 |

- The Tomocube reports RI differences about **2.2× smaller** than expected from the dn/dc of proteins
  (0.083 instead of 0.185 mL/g): it recovers about 45% of the cells' RI contrast.
- After calibration, the dry-mass density of the cells is **about 300 mg/mL**, close to the 282 mg/mL
  measured by Odermatt et al. 2021 with quantitative phase imaging.
- The density of each cell, C_BSA + Δn / 0.083, is about the same in all four conditions
  (medians 294–312 mg/mL), as expected if BSA does not change the cells.
- For this instrument and these settings: **C (mg/mL) = Δn / 0.083 × 1000**.

![Calibration](Figures/BSA_calibration.png)

## Limits

- About a third of the cells are cut in two by the segmentation and removed by the corner filter, so
  long cells (probably dividing) are under-represented.
- A few very bright cells (probably dead) are kept; medians limit their effect.
- The effective dn/dc applies to objects of the size of yeast cells imaged with these settings.

## Credits

The segmentation, shape and middle-line functions in `code/tomocube_tools.py` come from
[JoelLEMI/RI_cells](https://github.com/JoelLEMI/RI_cells) (commit 7b8c973).
