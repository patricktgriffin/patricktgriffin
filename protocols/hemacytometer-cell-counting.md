# Hemacytometer cell counting — top-left corner square

Reference protocol for counting cells in the **top-left large corner square** of an
improved Neubauer hemacytometer, imaged on an EVOS M5000 (DAPI / Hoechst channel
typical, but works for brightfield + trypan blue too).

Future Claude sessions can `Read` this file plus `count_cells_topleft.py` and use them
as a starting point. Adapt thresholds and size filters to the specific stain and
magnification used.

---

## 1. Hemacytometer geometry (improved Neubauer)

- The ruled area is a 3 × 3 grid of large squares, each **1 mm × 1 mm**.
- The **four corner large squares** are each subdivided into a **4 × 4 grid** of
  smaller squares (used for WBCs and most adherent / suspension cell lines).
- The center large square is subdivided into a **5 × 5 grid** of smaller squares
  (each further subdivided 4 × 4 — used for RBCs).
- Chamber depth between coverslip and ruled surface: **0.1 mm**.
- Volume above one large corner square:
  `1 mm × 1 mm × 0.1 mm = 0.1 µL = 1 × 10⁻⁴ mL`.

The "top-left corner" referenced in this protocol is the 1 mm × 1 mm square in the
upper-left of the 3 × 3 grid, bounded by **triple lines** on its inner edges. The
relevant counting region is everything inside those triple lines.

## 2. Sample loading

1. Resuspend cells thoroughly. For viability, mix 1:1 with 0.4% trypan blue
   (record the dilution factor — usually 2).
2. Clean the chamber and coverslip with 70% ethanol, dry, and seat the coverslip so
   Newton's rings are visible.
3. Pipette **10 µL** under the coverslip at the V-notch. The chamber should fill by
   capillary action — do **not** overfill (flooding the moat invalidates the volume).
4. Let the sample settle ~30 s before imaging so cells stop drifting.

## 3. Imaging on the EVOS M5000

- Objective: **10×** is standard. The full 1 mm × 1 mm corner fits in one field at 4×
  but cells are too small to score accurately; at 10× you'll tile / scroll across the
  4 × 4 sub-grid.
- Channel: **DAPI** for Hoechst/DAPI-stained nuclei (as in the reference image), or
  **Trans / brightfield** for trypan blue.
- Use the "#" grid overlay button (visible in the EVOS toolbar) only as a visual aid —
  the hemacytometer's own etched grid is the source of truth.
- Save the image as TIFF (preferred) or PNG. Note the scale bar (a 1 mm × 1 mm corner
  ≈ 750 µm scale-bar-and-a-third at 10×).

## 4. Counting rules

Score every cell whose **center** lies inside the 1 mm × 1 mm corner square. To avoid
double-counting cells on shared boundaries, use the standard **"L" rule**:

- **Include** cells touching the **top** and **left** edges of the large square.
- **Exclude** cells touching the **bottom** and **right** edges.

If counting viability with trypan blue:
- Live cells exclude dye → bright/refractile.
- Dead cells take up dye → uniformly blue.
- Score live and dead separately.

For consistent statistics, count **all four corner squares** and average. Re-count if
any single corner deviates by >10% from the mean (suggests uneven loading).

## 5. Concentration calculation

For one large corner square (1 mm × 1 mm × 0.1 mm = 10⁻⁴ mL):

```
cells/mL = mean_count_per_large_square × 10⁴ × dilution_factor
```

- `dilution_factor` = 2 for a 1:1 trypan blue mix; 1 for unmixed.
- For total cells in the original suspension:
  `total = cells/mL × volume_mL`.

Viability:
```
% viable = live / (live + dead) × 100
```

## 6. Automated counting

See [`count_cells_topleft.py`](./count_cells_topleft.py). The script:

1. Loads an image of (at minimum) the top-left large square.
2. Optionally crops to a user-specified bounding box for that square.
3. Segments fluorescent nuclei via Gaussian blur → Otsu threshold → watershed split of
   touching nuclei.
4. Applies the top/left-include, bottom/right-exclude L-rule based on each object's
   centroid relative to the crop box.
5. Reports the raw count and an estimated cells/mL given a dilution factor.

Run it with:

```
python protocols/count_cells_topleft.py path/to/image.tif \
    --bbox x0,y0,x1,y1 \
    --min-area 30 --max-area 1500 \
    --dilution 2
```

If `--bbox` is omitted the script assumes the image already shows just the corner
square. Tune `--min-area` / `--max-area` (in pixels) to the stain and magnification —
defaults are reasonable for 10× DAPI on the EVOS M5000.

## 7. Sanity checks before trusting any count

- Are the cells in focus across the field? Out-of-focus halos inflate counts.
- Are clumps being scored as one or split correctly? Inspect the labeled overlay
  the script writes next to the input image.
- Is the chamber properly filled? Empty regions in the corner bias counts low.
- Is the dilution factor right? This is the most common source of 2× errors.
- For low concentrations (<5 cells per corner), count more corners or concentrate the
  sample — Poisson noise dominates at low counts.
