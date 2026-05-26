"""Count cells inside the top-left large corner square of an improved Neubauer
hemacytometer.

See ``hemacytometer-cell-counting.md`` in this directory for the wet-lab protocol
this script automates. The script is intentionally written to be readable and
adjustable by future Claude sessions — every magic number is exposed on the CLI.

Pipeline
--------
1. Read the input image (TIFF/PNG/JPG). RGB is converted to grayscale by using the
   blue channel when ``--channel blue`` (default, matches DAPI/Hoechst), or by
   averaging when ``--channel gray``.
2. Optionally crop to the bounding box of the 1 mm × 1 mm top-left corner square,
   supplied as ``--bbox x0,y0,x1,y1`` in pixel coordinates.
3. Gaussian blur → Otsu threshold → fill holes → distance-transform watershed to
   split touching nuclei → label connected components.
4. Filter components by area (``--min-area`` / ``--max-area``, in pixels).
5. Apply the hemacytometer L-rule: a cell counts if its centroid is inside the
   crop and *not* touching the bottom or right edge (cells on the top and left
   edges are kept).
6. Print the count, an estimated concentration, and write a labeled overlay PNG
   alongside the input for visual QC.

Dependencies
------------
``numpy``, ``scikit-image``, ``scipy``, ``imageio``, ``matplotlib`` (only used to
write the QC overlay).
"""

from __future__ import annotations

import argparse
import os
from dataclasses import dataclass

import imageio.v3 as iio
import numpy as np
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation, util


# Volume above one 1 mm × 1 mm × 0.1 mm corner square, in mL.
CORNER_VOLUME_ML = 1e-4


@dataclass
class CountResult:
    raw_objects: int
    counted: int
    excluded_border: int
    excluded_size: int
    cells_per_ml: float
    label_image: np.ndarray


def load_image(path: str, channel: str) -> np.ndarray:
    img = iio.imread(path)
    if img.ndim == 2:
        gray = img
    elif img.ndim == 3:
        if channel == "blue":
            gray = img[..., 2]
        elif channel == "green":
            gray = img[..., 1]
        elif channel == "red":
            gray = img[..., 0]
        elif channel == "gray":
            gray = img[..., :3].mean(axis=-1)
        else:
            raise ValueError(f"unknown channel {channel!r}")
    else:
        raise ValueError(f"unsupported image shape {img.shape}")
    return util.img_as_float(gray)


def crop_to_bbox(img: np.ndarray, bbox: tuple[int, int, int, int] | None) -> tuple[np.ndarray, tuple[int, int, int, int]]:
    h, w = img.shape[:2]
    if bbox is None:
        return img, (0, 0, w, h)
    x0, y0, x1, y1 = bbox
    x0 = max(0, x0); y0 = max(0, y0)
    x1 = min(w, x1); y1 = min(h, y1)
    if x1 <= x0 or y1 <= y0:
        raise ValueError(f"invalid bbox {bbox} for image of size {w}x{h}")
    return img[y0:y1, x0:x1], (x0, y0, x1, y1)


def segment_nuclei(gray: np.ndarray, sigma: float) -> np.ndarray:
    """Return an int label image: 0 = background, 1..N = candidate nuclei."""
    blurred = filters.gaussian(gray, sigma=sigma, preserve_range=True)
    try:
        thresh = filters.threshold_otsu(blurred)
    except ValueError:
        # Flat image — nothing to segment.
        return np.zeros_like(gray, dtype=np.int32)
    binary = blurred > thresh
    binary = ndi.binary_fill_holes(binary)
    # Watershed split of touching nuclei using the distance transform.
    distance = ndi.distance_transform_edt(binary)
    # ``min_distance`` keeps adjacent maxima from over-segmenting.
    from skimage.feature import peak_local_max
    coords = peak_local_max(
        distance,
        min_distance=int(max(3, sigma * 2)),
        labels=binary,
    )
    peak_mask = np.zeros_like(distance, dtype=bool)
    if coords.size:
        peak_mask[tuple(coords.T)] = True
    markers, _ = ndi.label(peak_mask)
    labels = segmentation.watershed(-distance, markers, mask=binary)
    return labels.astype(np.int32)


def apply_l_rule(labels: np.ndarray, min_area: int, max_area: int) -> CountResult:
    """Count labeled objects under the hemacytometer L-rule (include top+left,
    exclude bottom+right). The crop's edges are treated as the corner square's
    edges."""
    h, w = labels.shape
    props = measure.regionprops(labels)

    kept = np.zeros_like(labels, dtype=np.int32)
    counted = 0
    excluded_size = 0
    excluded_border = 0
    next_id = 1
    for p in props:
        if p.area < min_area or p.area > max_area:
            excluded_size += 1
            continue
        cy, cx = p.centroid
        # Exclude if centroid is on the bottom or right boundary.
        # Use a 1-pixel tolerance.
        if cx >= w - 1 or cy >= h - 1:
            excluded_border += 1
            continue
        kept[labels == p.label] = next_id
        next_id += 1
        counted += 1

    return CountResult(
        raw_objects=len(props),
        counted=counted,
        excluded_border=excluded_border,
        excluded_size=excluded_size,
        cells_per_ml=0.0,
        label_image=kept,
    )


def write_overlay(input_path: str, gray: np.ndarray, labels: np.ndarray, out_path: str) -> None:
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 8), dpi=120)
    ax.imshow(gray, cmap="gray")
    overlay = np.ma.masked_where(labels == 0, labels)
    ax.imshow(overlay, cmap="nipy_spectral", alpha=0.45)
    for p in measure.regionprops(labels):
        cy, cx = p.centroid
        ax.plot(cx, cy, "r+", markersize=4)
    ax.set_title(f"{os.path.basename(input_path)}  •  counted = {labels.max()}")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def parse_bbox(s: str | None) -> tuple[int, int, int, int] | None:
    if s is None:
        return None
    try:
        x0, y0, x1, y1 = (int(v) for v in s.split(","))
    except ValueError as e:
        raise argparse.ArgumentTypeError(f"bbox must be x0,y0,x1,y1 of ints: {e}") from None
    return x0, y0, x1, y1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("image", help="path to hemacytometer image (TIFF/PNG/JPG)")
    ap.add_argument("--bbox", type=parse_bbox, default=None,
                    help="x0,y0,x1,y1 in pixels of the top-left 1mm x 1mm square; "
                         "omit if the image is already cropped to that square")
    ap.add_argument("--channel", choices=["blue", "green", "red", "gray"], default="blue",
                    help="channel to use for fluorescent images (default blue, for DAPI)")
    ap.add_argument("--sigma", type=float, default=1.5,
                    help="Gaussian blur sigma in pixels before thresholding")
    ap.add_argument("--min-area", type=int, default=30,
                    help="minimum object area (pixels) to count")
    ap.add_argument("--max-area", type=int, default=1500,
                    help="maximum object area (pixels) to count — filters out clumps/debris")
    ap.add_argument("--dilution", type=float, default=1.0,
                    help="dilution factor (e.g. 2 for 1:1 trypan blue mix)")
    ap.add_argument("--overlay", default=None,
                    help="output path for QC overlay PNG (default: <input>_counted.png)")
    args = ap.parse_args()

    gray_full = load_image(args.image, args.channel)
    gray, bbox = crop_to_bbox(gray_full, args.bbox)

    labels = segment_nuclei(gray, sigma=args.sigma)
    result = apply_l_rule(labels, min_area=args.min_area, max_area=args.max_area)
    result.cells_per_ml = result.counted * (1.0 / CORNER_VOLUME_ML) * args.dilution

    overlay_path = args.overlay or os.path.splitext(args.image)[0] + "_counted.png"
    write_overlay(args.image, gray, result.label_image, overlay_path)

    print(f"image:              {args.image}")
    print(f"crop bbox (x0,y0,x1,y1): {bbox}")
    print(f"raw segmented objects:   {result.raw_objects}")
    print(f"excluded by size:        {result.excluded_size}")
    print(f"excluded by L-rule:      {result.excluded_border}")
    print(f"counted in corner:       {result.counted}")
    print(f"dilution factor:         {args.dilution}")
    print(f"estimated cells/mL:      {result.cells_per_ml:.3e}")
    print(f"overlay written to:      {overlay_path}")


if __name__ == "__main__":
    main()
