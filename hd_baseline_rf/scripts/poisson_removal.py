"""Remove a Poisson draw of spikes from each disjoint physical trial interval."""
import numpy as np


def remove_trial_spikes(spike_times, trial_edges, baseline_hz, seed, unit_id):
    rng = np.random.default_rng(np.random.SeedSequence([seed, unit_id]))
    edges = np.searchsorted(spike_times, trial_edges, side='left')
    observed = np.diff(edges)
    requested = rng.poisson(baseline_hz * np.diff(trial_edges))
    removed = np.minimum(requested, observed)
    keep = np.ones(len(spike_times), dtype=bool)
    for trial in np.flatnonzero(removed):
        start, stop = edges[trial:trial + 2]
        if removed[trial] == observed[trial]:
            keep[start:stop] = False
        else:
            chosen = rng.choice(observed[trial], size=removed[trial], replace=False)
            keep[start + chosen] = False
    return keep, observed, requested, removed


def event_spike_counts(spike_times, absolute_edges):
    return np.diff(np.searchsorted(spike_times, absolute_edges, side='left'), axis=1)
