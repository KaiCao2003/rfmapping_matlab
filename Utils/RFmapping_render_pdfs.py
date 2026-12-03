"""Export RF maps in screen coordinates from MATLAB's per-unit response table."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from rf_screen_pdf import write_rf_pdf


def cell_edges(centers, singleton_width):
    """Extrapolate the two exterior half-bins from the measured center spacing."""
    if len(centers) == 1:
        return centers[0] + np.array([-0.5, 0.5]) * singleton_width
    spacing = np.diff(centers)
    if np.any(spacing <= 0):
        raise ValueError("RF centers must increase in raw screen-coordinate order.")
    return np.r_[centers[0] - spacing[0]/2, centers[:-1] + spacing/2,
                 centers[-1] + spacing[-1]/2]


def render(args):
    nx, ny = len(args.x_deg), len(args.y_deg)
    x_limits = np.array([-0.5, 0.5]) * args.screen_deg
    y_limits = x_limits * args.screen_height_px / args.screen_width_px
    x_edges = cell_edges(args.x_deg, args.singleton_size_deg)
    if args.full_height and ny != 1:
        raise ValueError("A full-height bar map must have exactly one elevation row.")
    y_edges = y_limits if args.full_height else cell_edges(args.y_deg, args.singleton_size_deg)
    expected_rows = np.repeat(np.arange(1, ny+1), nx)
    expected_cols = np.tile(np.arange(1, nx+1), ny)
    args.output.mkdir(parents=True, exist_ok=True)
    fields = ["unit_id", "row", "col", "rf_value", "occupancy_time_sec", "response_units"]
    cells_per_unit = nx * ny
    # MATLAB writes complete units in row-major order. Bound each read to about 64K cells.
    batch_rows = max(1, 65536 // cells_per_unit) * cells_per_unit
    count = 0
    selected = set(args.unit_ids) if args.unit_ids else None
    for frame in pd.read_csv(args.csv, usecols=fields, chunksize=batch_rows):
        for unit_id, cells in frame.groupby("unit_id", sort=False):
            if selected is not None and unit_id not in selected:
                continue
            if not (np.array_equal(cells["row"], expected_rows) and
                    np.array_equal(cells["col"], expected_cols)):
                raise ValueError(f"CSV spatial grid does not match the coordinates of unit {unit_id}.")
            # Both MATLAB writers reverse acquisition Y for the CSV. Restore raw Y (downwards).
            values = cells["rf_value"].to_numpy(dtype=float, copy=True)
            values[cells["occupancy_time_sec"].to_numpy() <= 0] = np.nan
            rf = values.reshape(ny, nx)[::-1]
            output = args.output / f"unit_{unit_id}.pdf"
            write_rf_pdf(output, rf, x_edges, y_edges, x_limits, y_limits, int(unit_id),
                         args.lum, cells["response_units"].iat[0], args.full_height)
            if selected is not None:
                selected.remove(unit_id)
            count += 1
    if selected:
        raise ValueError(f"Requested units absent from CSV: {sorted(selected)}")
    print(f"Exported {count} unit PDFs to {args.output}", flush=True)


def degrees(text):
    return np.array([float(value) for value in text.split(",")])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--x-deg", required=True, type=degrees)
    parser.add_argument("--y-deg", required=True, type=degrees)
    parser.add_argument("--screen-width-px", required=True, type=float)
    parser.add_argument("--screen-height-px", required=True, type=float)
    parser.add_argument("--screen-deg", required=True, type=float)
    parser.add_argument("--singleton-size-deg", required=True, type=float)
    parser.add_argument("--lum", required=True)
    parser.add_argument("--full-height", action="store_true")
    parser.add_argument("--unit-ids", type=lambda text: [int(v) for v in text.split(",")])
    render(parser.parse_args())


if __name__ == "__main__":
    main()
