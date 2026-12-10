"""Step 1 of the Tomocube BSA calibration: segment the cells and measure the
refractive index (RI) in the middle plane of each cell.

Data: fission yeast (WT 972, YES medium) imaged in YES + BSA at 0, 50, 100
and 181 mg/mL (images 1-3, 4-6, 7-9, 10-12), HT3D only (no fluorescence).
The Tomocube reconstruction gives RI relative to the medium-RI setting
(1.333 here), so the background reads about 1.3335 whatever the BSA.  What
is measured in a cell is therefore its RI difference with the real medium:
    delta_n = n_cell - n_medium(BSA)
which should fall linearly with BSA (step 2, bsa_calibration.py).

For each image:
1. Field middle plane: the HT3D slice where the cells are brightest (99th
   percentile).  Cellpose segments the MIP of that slice +- SEGMENT_HALF_SLICES.
2. Edge cells removed; shape rules as in the Tomocube pipeline: length,
   width, solidity, aspect, and no ~90 deg corner (cells cut by Cellpose).
3. Middle line, length, width, volume (Tomocube method, tomocube_tools.py).
4. Tilt: height of the cell along its middle line in HT3D (center of the
   upper half of the z profile), straight-line fit; cells whose two ends
   differ by more than MAX_HEIGHT_DIFFERENCE_UM are tilted and left out.
5. Cell middle plane: the slice where the mean RI inside the cell outline is
   highest.  In that plane:
   - RI_area:     mean RI over the cell outline
   - RI_volume:   mean weighted by the cell thickness above each pixel (rod
                  model), i.e. an estimate of the mean over the cell volume
   - RI_core:     mean over pixels >= CORE_UM inside the outline (no edge blur)
   - RI_line:     mean of the middle-line profile (median over 1.6 um across)
   n_medium = median RI of the pixels > 2 um from any object, in the same plane.
   "Objects" are all Cellpose cells (edge cells included) and every bright
   pixel of the MIP (Otsu threshold), so that cells Cellpose missed and
   debris are not counted as medium.

Run from the repository folder:
    uv run python code/bsa_cells.py                      # images in Images/
    uv run python code/bsa_cells.py "/path/to/tiffs"     # another image folder
    uv run python code/bsa_cells.py "/path/to/tiffs" "/path/to/results"
The full data set (12 HT3D stacks) was run with
    uv run python code/bsa_cells.py "/Volumes/JOELDATA3/2025-07-22 Tomocube MBL/tiffs"
"""

import csv
import re
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from cellpose import models
from scipy import ndimage
from skimage.filters import threshold_otsu
from skimage.measure import regionprops
from skimage.segmentation import find_boundaries

import tomocube_tools as tt

warnings.filterwarnings("ignore", message="Sparse invariant checks")

# ---------------------------------------------------------------- settings
# Repository folder (one level above this "code" folder).
REPO = Path(__file__).resolve().parent.parent
# Images: first argument, or the "Images" folder of the repository.
DATA_FOLDER = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "Images"
# Results: second argument, or the repository ("Data" and "Figures" folders).
RESULTS = Path(sys.argv[2]) if len(sys.argv) > 2 else REPO
DATA_OUT = RESULTS / "Data"
FIGURES_OUT = RESULTS / "Figures"

# BSA concentration (mg/mL) of each image number.
BSA_OF_IMAGE = {**dict.fromkeys((1, 2, 3), 0), **dict.fromkeys((4, 5, 6), 50),
                **dict.fromkeys((7, 8, 9), 100), **dict.fromkeys((10, 11, 12), 181)}

# Segmentation (same Cellpose settings as the Tomocube pipeline).
MODEL = "yeast_PhC_cp3"
CELL_DIAMETER_UM = 6.5
SEGMENT_HALF_SLICES = 2       # MIP of the field middle plane +- 2 slices

# Shape rules.  Length/width are wide limits that only catch obvious errors.
MIN_LENGTH_UM, MAX_LENGTH_UM = 5.5, 25
MIN_WIDTH_UM, MAX_WIDTH_UM = 3.0, 6.0
MIN_SOLIDITY = 0.92
MIN_ASPECT = 1.4
MAX_CORNER_ANGLE_DEG = 120

# Tilt filter (same as inplane_profiles.py in the Tomocube pipeline).
MAX_HEIGHT_DIFFERENCE_UM = 1.5
TIP_POINTS_SKIPPED = 5

# Middle-plane measurements.
CORE_UM = 0.6                 # "core": pixels at least this far inside the outline
BACKGROUND_DISTANCE_UM = 2.0  # medium: pixels farther than this from any cell
SEARCH_SLICES = 6             # cell middle plane searched within field plane +- 6
# ------------------------------------------------------------------------


def read_stack(path):
    """HT3D stack (RI x 10,000), pixel size (um) and z step (um)."""
    with tifffile.TiffFile(path) as tif:
        page = tif.pages[0]
        num, den = page.tags["XResolution"].value          # pixels per cm
        spacing = float(re.search(r"spacing=([\d.eE+-]+)",
                                  page.tags["ImageDescription"].value).group(1))
        stack = tif.asarray()
    return stack, 10_000 * den / num, spacing * 10_000


def image_number(path):
    return int(re.search(r"\.S(\d+)_HT3D", path.name).group(1))


def removal_reason(shape):
    reasons = []
    if not MIN_LENGTH_UM <= shape["length_um"] <= MAX_LENGTH_UM:
        reasons.append("length")
    if not MIN_WIDTH_UM <= shape["width_um"] <= MAX_WIDTH_UM:
        reasons.append("width")
    if shape["solidity"] < MIN_SOLIDITY:
        reasons.append("not convex")
    if shape["aspect"] < MIN_ASPECT:
        reasons.append("too round")
    if not reasons and shape["sharpest_angle_deg"] <= MAX_CORNER_ANGLE_DEG:
        reasons.append("corner ~90 deg")
    return ", ".join(reasons)


def cell_height(ht3d, line, pixel_size, z_step, medium):
    """Height (in slices) along the middle line and end-to-end height
    difference (um).  Same method as inplane_profiles.py."""
    offsets = tt.profile_offsets(pixel_size)
    points = line["middle"][None] + offsets[:, None, None] * line["minor_axis"]
    coords = [points[..., 1].ravel(), points[..., 0].ravel()]
    side = np.array([np.median(ndimage.map_coordinates(
        plane.astype(np.float64), coords, order=1).reshape(len(offsets), -1),
        axis=0) for plane in ht3d]) - medium
    top = np.clip(side - side.max(axis=0) / 2, 0, None)
    height = (top * np.arange(len(ht3d))[:, None]).sum(axis=0) / top.sum(axis=0)
    steps = np.linalg.norm(np.diff(line["middle"], axis=0), axis=1)
    distance = np.r_[0, np.cumsum(steps)] * pixel_size
    fit = slice(TIP_POINTS_SKIPPED, -TIP_POINTS_SKIPPED)
    slope = np.polyfit(distance[fit], height[fit], 1)[0]
    return side, height, slope * distance[-1] * z_step


def plane_means(plane, mask, width_um, pixel_size):
    """Mean RI over the outline, volume-weighted (rod model), and core."""
    inside = ndimage.distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1] * pixel_size
    radius = width_um / 2
    depth = np.minimum(inside, radius)
    thickness = 2 * np.sqrt(np.clip(radius**2 - (radius - depth)**2, 0, None))
    values = plane[mask]
    core = inside >= CORE_UM
    return (values.mean(),
            (values * thickness[mask]).sum() / thickness[mask].sum(),
            plane[core].mean() if core.any() else np.nan)


def draw_overview(path, mip, labels, status, pixel_size, title):
    """Field picture: green kept, cyan tilted, red wrong shape."""
    colors = {"kept": (0.1, 0.9, 0.1), "tilted": (0.0, 0.9, 0.9),
              "shape": (0.95, 0.15, 0.15)}
    low, high = np.percentile(mip, [1, 99.8])
    gray = np.clip((mip - low) / (high - low), 0, 1)
    rgb = np.dstack([gray] * 3)
    for kind, color in colors.items():
        cells = np.where(np.isin(labels, [c for c, s in status.items() if s == kind]),
                         labels, 0)
        rgb[find_boundaries(cells, mode="inner")] = color
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(rgb, extent=(0, mip.shape[1] * pixel_size, mip.shape[0] * pixel_size, 0))
    for region in regionprops(labels):
        if status[region.label] in ("kept", "tilted"):
            y, x = region.centroid
            ax.text(x * pixel_size, y * pixel_size, str(region.label), fontsize=7,
                    color="yellow", ha="center", va="center")
    counts = {k: sum(s == k for s in status.values()) for k in colors}
    ax.set_title(f"{title}\ngreen kept {counts['kept']}, cyan tilted {counts['tilted']}, "
                 f"red wrong shape {counts['shape']}", fontsize=10)
    ax.set_xlabel("µm")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_cell(path, plane, region, contour, line, distance, ri, side, height,
              mid_slice, z_step, pixel_size, title):
    """Cell in its middle plane, RI profile along the middle line, side view."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6),
                             gridspec_kw={"width_ratios": [1, 1.3, 1.3]})
    r0, c0, r1, c1 = region.bbox
    pad = 8
    r0, c0 = max(r0 - pad, 0), max(c0 - pad, 0)
    crop = plane[r0:r1 + pad, c0:c1 + pad] / tt.RI_SCALE
    ax = axes[0]
    ax.imshow(crop, cmap="gray")
    ax.plot(contour[:, 0] - c0, contour[:, 1] - r0, "--", color="tab:blue", lw=1)
    ax.plot(line["middle"][:, 0] - c0, line["middle"][:, 1] - r0, ".",
            color="tab:orange", ms=3)
    ax.set_title(f"Middle plane: slice {mid_slice}", fontsize=9, loc="left")
    ax.axis("off")

    ax = axes[1]
    ax.plot(distance, ri, color="tab:blue")
    ax.set_xlabel("Distance along the middle line (µm)")
    ax.set_ylabel("RI (median over 1.6 µm)")
    ax.set_title(title, fontsize=9, loc="left")

    ax = axes[2]
    ax.imshow(side, aspect="auto", cmap="gray", origin="upper",
              extent=(distance[0], distance[-1], len(side) - 0.5, -0.5))
    ax.plot(distance, height, color="red", lw=1, label="height of the cell")
    ax.axhline(mid_slice, color="cyan", lw=1, label="middle plane")
    ax.set_ylim(mid_slice + 10, mid_slice - 10)
    ax.set_xlabel("Distance from tip 1 (µm)")
    ax.set_ylabel("HT3D slice")
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def process(path, model):
    stem = path.name.replace("_HT3D_0.tiff", "")
    number = image_number(path)
    bsa = BSA_OF_IMAGE[number]
    ht3d, pixel_size, z_step = read_stack(path)
    field_plane = int(np.argmax([np.percentile(s, 99) for s in ht3d]))
    first = max(field_plane - SEGMENT_HALF_SLICES, 0)
    mip = ht3d[first:field_plane + SEGMENT_HALF_SLICES + 1].max(axis=0)

    labels, _, _ = model.eval(mip.astype(np.float32), channels=[0, 0],
                              diameter=CELL_DIAMETER_UM / pixel_size,
                              invert=True, niter=2000)
    # Medium: far from every object, edge cells and missed cells included.
    objects = (labels > 0) | (mip > threshold_otsu(mip))
    far = BACKGROUND_DISTANCE_UM / pixel_size
    outside = ndimage.distance_transform_edt(~objects) > far

    labels = tt.remove_edge_cells(labels, mip, pixel_size)
    shapes = {s["cell"]: s for s in tt.measure_cells(labels, pixel_size)}
    medium_3d = np.median(ht3d[field_plane][outside])

    cell_folder = FIGURES_OUT / "cells" / f"S{number:03d}"
    cell_folder.mkdir(parents=True, exist_ok=True)
    rows, profiles, status = [], [], {}
    search = range(max(field_plane - SEARCH_SLICES, 0),
                   min(field_plane + SEARCH_SLICES + 1, len(ht3d)))
    for region in regionprops(labels):
        shape = shapes[region.label]
        reason = removal_reason(shape)
        row = {"bsa_mg_ml": bsa, "image": number, "file": stem, "cell": region.label,
               "removed_because": reason}
        if reason:
            status[region.label] = "shape"
            rows.append(row)
            continue
        contour = tt.cell_contour(region.image) + [region.bbox[1], region.bbox[0]]
        line = tt.middle_line(contour)
        length, width, volume = tt.measure(line, pixel_size)
        side, height, height_diff = cell_height(ht3d, line, pixel_size, z_step, medium_3d)
        tilted = bool(abs(height_diff) > MAX_HEIGHT_DIFFERENCE_UM)
        status[region.label] = "tilted" if tilted else "kept"

        sl, mask = region.slice, region.image
        means = [ht3d[z][sl][mask].mean() for z in search]
        mid = search[int(np.argmax(means))]
        plane = ht3d[mid].astype(np.float64)
        n_medium = np.median(plane[outside]) / tt.RI_SCALE
        area, vol, core = (v / tt.RI_SCALE for v in
                           plane_means(plane[sl], mask, width, pixel_size))
        distance, ri, _ = tt.ri_profile(plane, line, pixel_size)

        row.update({
            "tilted": tilted, "length_um": round(length, 3), "width_um": round(width, 3),
            "volume_um3": round(volume, 2), "height_difference_um": round(height_diff, 2),
            "mid_slice": mid, "field_plane": field_plane, "n_medium": round(n_medium, 5),
            "RI_area": round(area, 5), "RI_volume": round(vol, 5),
            "RI_core": round(core, 5), "RI_line": round(float(np.mean(ri)), 5),
        })
        for key in ("area", "volume", "core", "line"):
            row[f"delta_n_{key}"] = round(row[f"RI_{key}"] - n_medium, 5)
        rows.append(row)
        profiles += [{"bsa_mg_ml": bsa, "image": number, "cell": region.label,
                      "tilted": tilted, "distance_um": round(d, 3), "RI": round(v, 5)}
                     for d, v in zip(distance, ri)]
        plot_cell(cell_folder / f"cell_{region.label:03d}.png", plane, region, contour,
                  line, distance, ri, side, height, mid, z_step, pixel_size,
                  f"S{number:03d} cell {region.label}, BSA {bsa} mg/mL"
                  f"{', TILTED' if tilted else ''}: Δn = {row['delta_n_volume']:.4f}")

    draw_overview(FIGURES_OUT / "segmentation" / f"S{number:03d}_BSA{bsa}_cells.png",
                  mip, labels, status, pixel_size,
                  f"S{number:03d}, BSA {bsa} mg/mL, MIP of slices "
                  f"{first}-{field_plane + SEGMENT_HALF_SLICES}")
    tifffile.imwrite(DATA_OUT / "labels" / f"S{number:03d}_labels.tif",
                     labels.astype(np.uint16))
    kept = [r for r in rows if r.get("tilted") is False]
    print(f"S{number:03d} BSA {bsa:3d}: field plane {field_plane}, {len(rows)} cells, "
          f"{len(kept)} kept, {sum(s == 'tilted' for s in status.values())} tilted, "
          f"{sum(s == 'shape' for s in status.values())} wrong shape; median "
          f"delta_n (volume) {np.median([r['delta_n_volume'] for r in kept]):.4f}")
    return rows, profiles


def write_csv(path, rows):
    fields = []
    for row in rows:
        fields += [k for k in row if k not in fields]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    for folder in (DATA_OUT / "labels", FIGURES_OUT / "segmentation"):
        folder.mkdir(parents=True, exist_ok=True)
    model = models.CellposeModel(model_type=MODEL)
    all_rows, all_profiles = [], []
    paths = sorted(DATA_FOLDER.glob("*_HT3D_0.tiff"), key=image_number)
    if not paths:
        raise SystemExit(f"No *_HT3D_0.tiff file in {DATA_FOLDER}")
    for path in paths:
        rows, profiles = process(path, model)
        all_rows += rows
        all_profiles += profiles
    write_csv(DATA_OUT / "BSA_cells.csv", all_rows)
    write_csv(DATA_OUT / "BSA_profiles.csv", all_profiles)
    print("Saved", DATA_OUT / "BSA_cells.csv", "and", DATA_OUT / "BSA_profiles.csv")
