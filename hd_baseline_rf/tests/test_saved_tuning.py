from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from correct_saved_tuning import prepare_tuning, tuning_lookup


def test_coarse_curve_pools_counts_and_exposure():
    occupancy = np.tile([1, 2, 3, 4, 5, 6], 30)
    counts = np.arange(180)[None, :] + 1
    tuning = dict(angle_bin_edges_deg=np.arange(0, 361, 2), occupancy_time_s=occupancy,
                  spike_counts=counts, firing_rate_hz=counts / occupancy)
    rates, edges, dwell = prepare_tuning(tuning, False, 12)
    np.testing.assert_array_equal(edges, np.arange(0, 361, 12))
    np.testing.assert_array_equal(dwell, np.full(30, 21))
    assert rates[0, 1] == 57 / 21
    assert rates[0, 1] != np.mean(tuning['firing_rate_hz'][0, 6:12])


def test_fine_resolution_keeps_saved_rates():
    tuning = dict(angle_bin_edges_deg=np.arange(0, 361, 2), occupancy_time_s=np.ones(180),
                  firing_rate_hz=np.arange(180)[None, :])
    rates, edges, dwell = prepare_tuning(tuning, True, .375)
    np.testing.assert_array_equal(rates, tuning['firing_rate_hz'])
    np.testing.assert_array_equal(edges, tuning['angle_bin_edges_deg'])
    np.testing.assert_array_equal(dwell, tuning['occupancy_time_s'])


def test_lookup_uses_unit_identity_calibration_and_circular_edges():
    tuning = dict(unit_id=[261, 243])
    rates = np.array([[10, 20, 30], [40, 50, 60]])
    selected, angles, bins, trial_hz = tuning_lookup(tuning, rates, np.array([0, 120, 240, 360]),
                                                    [243, 261], np.array([357.5, 117.5, 237.5, 357.4]), 2.5)
    np.testing.assert_array_equal(bins, [0, 1, 2, 2])
    np.testing.assert_array_equal(trial_hz, [[40, 50, 60, 60], [10, 20, 30, 30]])
