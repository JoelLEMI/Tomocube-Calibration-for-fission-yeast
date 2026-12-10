"""Shared tools for the Tomocube BSA analysis.

The functions below are copied unchanged from the Tomocube RI_cells pipeline
(github.com/JoelLEMI/RI_cells, commit 7b8c973), so cells are segmented,
filtered and measured the same way as in that analysis:
- remove_edge_cells        from segment_cells.py
- sharpest_angle,
  measure_cells            from segment_cells_shape.py
- cell_contour ... ri_profile  from cell_profiles.py  (middle line, length,
                           width, volume, RI profile across 1.6 um)

Only the settings they need are defined here.
"""

import warnings

import numpy as np
from scipy import ndimage
from shapely.geometry import Point, Polygon
from skimage.filters import threshold_otsu
from skimage.measure import find_contours, label, regionprops
from skimage.segmentation import clear_border, relabel_sequential

# HT values = refractive index x 10,000.
RI_SCALE = 10_000

# Edge cells (segment_cells.py): cells closer than EDGE_MARGIN_UM to the
# image edge are removed, and so are cells sharing a border of at least
# EDGE_CONTACT_UM with them (usually the other half of a cut cell).
EDGE_MARGIN_UM = 0.5
EDGE_CONTACT_UM = 1.5

# Corner filter (segment_cells_shape.py): arms used to measure the outline angle.
CORNER_ARM_UM = 0.9

# Middle line and profile (cell_profiles.py).
NUM_POINTS = 50              # points along the middle line
STEP_PX = 0.1                # step used to walk along an axis to the contour
PROFILE_WIDTH_UM = 1.6       # each profile value: across 1.6 um ...
PROFILE_AVERAGE = "median"   # ... median of the pixels
GRANULE_RI = None            # no granule removal


# from Tomocube/segment_cells.py
def remove_edge_cells(labels, image, pixel_size, margin_um=EDGE_MARGIN_UM,
                      contact_um=EDGE_CONTACT_UM):
    """Remove the cells that touch the edge of the field of view.

    These cells are cut by the edge, so their size and shape are wrong.
    1. Cellpose often stops a cut cell 1-3 pixels before the edge, so every
       cell that comes within margin_um of the edge is removed.
    2. Cellpose sometimes keeps only part of a cut cell: the part at the edge
       is either a separate cell (removed in step 1) or not segmented at all.
       So a cell that shares a border of at least contact_um with an edge
       cell, or with unsegmented bright pixels (Otsu) connected to the edge,
       is removed too.
    The remaining cells are renumbered 1, 2, 3 ... without gaps.
    """
    margin = round(margin_um / pixel_size)
    kept = clear_border(labels, buffer_size=margin)

    # Bright pixels that are not inside any cell and are connected to the edge.
    bright = image > threshold_otsu(image)
    unsegmented = clear_border(label(bright & (labels == 0)), buffer_size=margin)
    unsegmented_at_edge = (bright & (labels == 0)) & (unsegmented == 0)

    edge_cells = ((labels > 0) & (kept == 0)) | unsegmented_at_edge

    # Count, for each kept cell, its pixels that touch an edge-cell pixel
    # (left, right, up or down neighbor).
    touches_edge_cell = np.zeros(labels.shape, dtype=bool)
    touches_edge_cell[1:, :] |= edge_cells[:-1, :]
    touches_edge_cell[:-1, :] |= edge_cells[1:, :]
    touches_edge_cell[:, 1:] |= edge_cells[:, :-1]
    touches_edge_cell[:, :-1] |= edge_cells[:, 1:]
    contact = np.bincount(kept[touches_edge_cell & (kept > 0)],
                          minlength=kept.max() + 1)
    pieces = np.nonzero(contact >= contact_um / pixel_size)[0]
    kept[np.isin(kept, pieces)] = 0

    kept, _, _ = relabel_sequential(kept)
    return kept


# from Tomocube/segment_cells_shape.py
def sharpest_angle(cell_image, pixel_size):
    """Return the sharpest angle (degrees) along the outline of one cell.

    The outline is smoothed a little (to ignore pixel steps), resampled every
    pixel, and at each point the angle between the two arms going
    CORNER_ARM_UM forward and backward along the outline is measured.
    180 = straight line, 90 = right-angle corner.
    """
    smooth = ndimage.gaussian_filter(np.pad(cell_image, 3).astype(float), 1.0)
    outlines = find_contours(smooth, 0.5)
    if not outlines:
        # Tiny object (a few pixels): after smoothing it never reaches 0.5,
        # so it has no outline.  It is removed as "too short" anyway.
        return np.nan
    outline = max(outlines, key=len)

    # Resample the outline at one point per pixel of length.
    distance = np.r_[0, np.cumsum(np.hypot(*np.diff(outline, axis=0).T))]
    steps = np.arange(0, distance[-1], 1.0)
    outline = np.column_stack([np.interp(steps, distance, outline[:, 0]),
                               np.interp(steps, distance, outline[:, 1])])

    arm = max(2, round(CORNER_ARM_UM / pixel_size))
    backward = np.roll(outline, arm, axis=0) - outline
    forward = np.roll(outline, -arm, axis=0) - outline
    cosine = (backward * forward).sum(axis=1) / (
        np.hypot(*backward.T) * np.hypot(*forward.T))
    return np.degrees(np.arccos(np.clip(cosine, -1, 1))).min()


# from Tomocube/segment_cells_shape.py
def measure_cells(cells, pixel_size):
    """Return a list with the measurements of each cell, in micrometers."""
    shapes = []
    for region in regionprops(cells):
        inside = np.pad(region.image, 1)
        width = 2 * ndimage.distance_transform_edt(inside).max() * pixel_size
        length = region.feret_diameter_max * pixel_size
        shapes.append({
            "cell": region.label,
            "length_um": length,
            "width_um": width,
            "solidity": region.solidity,
            "aspect": length / width,
            "area_um2": region.area * pixel_size**2,
            "sharpest_angle_deg": sharpest_angle(region.image, pixel_size),
        })
    return shapes


# from Tomocube/cell_profiles.py
def cell_contour(cell_mask):
    """Return the contour of a cell as (x, y) coordinates in pixels."""
    padded = np.pad(cell_mask, 1)
    contour = max(find_contours(padded.astype(float), 0.5), key=len) - 1
    return contour[:, ::-1]          # (row, col) -> (x, y)


# from Tomocube/cell_profiles.py
def cell_axes(contour):
    """Long and short axis directions from the covariance of the contour."""
    eigenvalues, eigenvectors = np.linalg.eigh(np.cov(contour, rowvar=False))
    major_axis = eigenvectors[:, np.argmax(eigenvalues)]
    minor_axis = eigenvectors[:, np.argmin(eigenvalues)]
    return major_axis, minor_axis


# from Tomocube/cell_profiles.py
def last_inside(start, direction, polygon):
    """Walk from start along direction; return the last point inside the cell."""
    last = tuple(start)
    for t in np.arange(0, 100, STEP_PX):
        point = start + t * direction
        if polygon.contains(Point(point)):
            last = tuple(point)
    return np.array(last)


# from Tomocube/cell_profiles.py
def chord(start, direction, polygon):
    """Both ends of the line through start, along direction, inside the cell."""
    return (last_inside(start, direction, polygon),
            last_inside(start, -direction, polygon))


# from Tomocube/cell_profiles.py
def middle_line(contour):
    """Measure one cell from its contour (all in pixels).

    Returns a dict with the middle line, the tips, the width ends, and the
    radius of each cross-section.
    """
    polygon = Polygon(contour)
    center = contour.mean(axis=0)
    major_axis, minor_axis = cell_axes(contour)

    tip_1, tip_2 = chord(center, major_axis, polygon)
    width_1, width_2 = chord(center, minor_axis, polygon)

    # Points along the long axis.  (The notebook steps along x; stepping along
    # the axis itself gives the same points and also works for vertical cells.)
    along = np.linspace(tip_1, tip_2, NUM_POINTS)
    sides = [chord(point, minor_axis, polygon) for point in along]
    middle = np.array([(left + right) / 2 for left, right in sides])
    radius = np.array([np.linalg.norm(left - mid)
                       for (left, _), mid in zip(sides, middle)])
    return {"middle": middle, "tips": (tip_1, tip_2),
            "width_ends": (width_1, width_2), "along": along,
            "radius": radius, "minor_axis": minor_axis}


# from Tomocube/cell_profiles.py
def measure(line, pixel_size):
    """Length, width and volume (um, um, um^3) as in the JL396 notebook."""
    middle = line["middle"]
    length = np.sum(np.linalg.norm(np.diff(middle, axis=0), axis=1)) * pixel_size
    width = np.linalg.norm(line["width_ends"][0] - line["width_ends"][1]) * pixel_size

    along = line["along"]
    radius = line["radius"] * pixel_size
    h = np.linalg.norm(along[1] - along[0]) * pixel_size       # slice thickness
    cap = np.linalg.norm(along[2] - along[0]) * pixel_size     # cap height
    caps = (np.pi * cap * (3 * radius[1]**2 + cap**2) / 6
            + np.pi * cap * (3 * radius[-2]**2 + cap**2) / 6)
    cones = sum(np.pi * h / 3 * (radius[j]**2 + radius[j + 1]**2
                                 + radius[j] * radius[j + 1])
                for j in range(1, len(radius) - 2))
    return length, width, cones + caps


# from Tomocube/cell_profiles.py
def profile_offsets(pixel_size):
    """Offsets (in pixels) across the line, one per pixel of PROFILE_WIDTH_UM."""
    half = PROFILE_WIDTH_UM / pixel_size / 2
    count = max(1, int(round(2 * half)) + 1)
    return np.linspace(-half, half, count) if half > 0 else np.zeros(1)


# from Tomocube/cell_profiles.py
def ri_profile(image, line, pixel_size):
    """Refractive index along the middle line, and distance from tip 1 (um).

    With PROFILE_WIDTH_UM > 0, each value is the mean (or median) of the
    pixels on a short line across the cell, centered on the middle line.
    With GRANULE_RI, the pixels above it (granules) are left out first.

    Also returns the fraction of pixels left out as granules.
    """
    middle = line["middle"]
    offsets = profile_offsets(pixel_size)
    # Sample points: shape (number of offsets, number of middle-line points, 2)
    points = middle[None, :, :] + offsets[:, None, None] * line["minor_axis"]
    values = ndimage.map_coordinates(
        image.astype(np.float64),
        [points[..., 1].ravel(), points[..., 0].ravel()], order=1,
    ).reshape(len(offsets), len(middle))
    granules = np.zeros(values.shape, dtype=bool)
    if GRANULE_RI is not None:
        granules = values > GRANULE_RI * RI_SCALE
    kept = np.where(granules, np.nan, values)
    average = np.nanmedian if PROFILE_AVERAGE == "median" else np.nanmean
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # all-granule points
        profile = average(kept, axis=0)

    steps = np.linalg.norm(np.diff(middle, axis=0), axis=1)
    distance = np.r_[0, np.cumsum(steps)] * pixel_size

    # Points where every pixel across the line is a granule: interpolate them
    # from the neighboring points (or keep all pixels if no point is left).
    empty = np.isnan(profile)
    if empty.all():
        profile = average(values, axis=0)
    elif empty.any():
        profile[empty] = np.interp(distance[empty], distance[~empty],
                                   profile[~empty])
    return distance, profile / RI_SCALE, granules.mean()
