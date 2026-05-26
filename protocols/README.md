# protocols/

Reference bench protocols and small analysis scripts. These are written so that a
future Claude Code session (or a human collaborator) can pick them up cold —
re-read the markdown, run the script, adjust parameters.

## Index

- [`hemacytometer-cell-counting.md`](./hemacytometer-cell-counting.md) — counting
  cells in the **top-left** large square of an improved Neubauer hemacytometer
  imaged on an EVOS M5000.
- [`count_cells_topleft.py`](./count_cells_topleft.py) — companion Python script
  that segments DAPI/Hoechst nuclei in the corner square and reports a count and
  an estimated cells/mL. See `requirements.txt` for dependencies.

## How a future Claude session should use this

1. `Read` the relevant `.md` file end-to-end before doing the task.
2. If an image is provided, ask whether it is already cropped to the 1 mm × 1 mm
   corner square or whether a `--bbox` is needed.
3. Confirm the dilution factor (commonly 2 for a 1:1 trypan blue mix) before
   reporting a concentration — wrong dilution is the most common 2× error.
4. Run the script, inspect the `_counted.png` overlay, and only then report the
   count.
