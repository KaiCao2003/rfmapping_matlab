from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from poisson_removal import remove_trial_spikes, event_spike_counts


def test_empty_and_saturated_trials_keep_integer_counts_and_boundaries():
    spikes = np.array([-.1, 0, .2, 1, 1, 1.9, 2, 3])
    keep, observed, requested, removed = remove_trial_spikes(spikes, np.array([0, 1, 2, 3]),
                                                          np.array([0., 1000., 0.]), 4, 243)
    np.testing.assert_array_equal(observed, [2, 3, 1])
    np.testing.assert_array_equal(removed, [0, 3, 0])
    np.testing.assert_array_equal(spikes[keep], [-.1, 0, .2, 2, 3])
    assert requested[1] > observed[1]


def test_poisson_draw_uses_onset_rate_and_actual_trial_duration():
    trial_edges = np.array([0., .1, .5, 1.5])
    rates = np.array([100., 25., 5.])
    spikes = np.linspace(0, 1.49, 500)
    keep, observed, requested, removed = remove_trial_spikes(spikes, trial_edges, rates, 9, 261)
    expected = np.random.default_rng(np.random.SeedSequence([9, 261])).poisson([10., 10., 5.])
    np.testing.assert_array_equal(requested, expected)
    np.testing.assert_array_equal(np.diff(np.searchsorted(spikes[~keep], trial_edges, side='left')), removed)
    assert removed.sum() == (~keep).sum()
    assert np.all(removed <= observed)


def test_repeatability_and_overlap_use_one_retained_spike_train():
    spikes = np.arange(.005, 2., .01)
    edges = np.arange(0., 2.1, .1)
    first = remove_trial_spikes(spikes, edges, np.full(20, 35.), 0, 243)
    repeated = remove_trial_spikes(spikes, edges, np.full(20, 35.), 0, 243)
    for a, b in zip(first, repeated):
        np.testing.assert_array_equal(a, b)
    absolute_edges = np.array([[.4, .5, .6, .7], [.5, .6, .7, .8]])
    counts = event_spike_counts(spikes[first[0]], absolute_edges)
    np.testing.assert_array_equal(counts[0, 1:], counts[1, :2])
    expected = [[np.count_nonzero((spikes[first[0]] >= lo) & (spikes[first[0]] < hi))
                 for lo, hi in zip(row[:-1], row[1:])] for row in absolute_edges]
    np.testing.assert_array_equal(counts, expected)
