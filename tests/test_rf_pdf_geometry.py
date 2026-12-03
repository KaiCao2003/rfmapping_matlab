"""Screen-coordinate regression cases for MATLAB's bottom-row-first response.csv."""
from pathlib import Path
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Utils"))
import RFmapping_render_pdfs as pdf


class ScreenGeometryTest(unittest.TestCase):
    def render_one(self, directory, y_centers, full_height):
        path = Path(directory)
        nx, ny = 30, len(y_centers)
        csv_rows = np.repeat(np.arange(1, ny + 1), nx)
        pd.DataFrame({
            "unit_id": 313, "row": csv_rows, "col": np.tile(np.arange(1, nx + 1), ny),
            "rf_value": csv_rows, "occupancy_time_sec": 1.0, "response_units": "Hz",
        }).to_csv(path / "response.csv", index=False)
        args = SimpleNamespace(x_deg=np.arange(-174, 180, 12), y_deg=y_centers,
                               screen_width_px=960, screen_height_px=240, screen_deg=360,
                               singleton_size_deg=12, full_height=full_height, lum="ON",
                               csv=path / "response.csv", output=path, unit_ids=[313])
        with patch.object(pdf, "write_rf_pdf") as draw:
            pdf.render(args)
        draw.assert_called_once()
        return draw.call_args.args

    def test_square_grid_places_first_csv_row_at_measured_screen_bottom(self):
        with tempfile.TemporaryDirectory() as directory:
            _, values, x, y, _, ylim, *_ = self.render_one(directory, np.arange(-39, 34, 12), False)
        np.testing.assert_array_equal(values[:, 0], [7, 6, 5, 4, 3, 2, 1])
        np.testing.assert_array_equal((x + 180) * 960 / 360, np.arange(31) * 32)
        np.testing.assert_array_equal((y - ylim[0]) * 960 / 360, np.arange(8) * 32)
        self.assertEqual((ylim[1] - y[-1]) * 960 / 360, 16)

    def test_bar_and_single_height_spot_have_different_vertical_coverage(self):
        for full_height, edges in ((True, [-45, 45]), (False, [-6, 6])):
            with self.subTest(full_height=full_height), tempfile.TemporaryDirectory() as directory:
                _, values, _, y, *_ = self.render_one(directory, np.array([0]), full_height)
                self.assertEqual(values.shape, (1, 30))
                np.testing.assert_array_equal(y, edges)
