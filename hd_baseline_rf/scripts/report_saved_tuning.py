"""Verify physical spike removal and compare selected units with existing S2/S3 RFs."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys

import numpy as np
from scipy.io import loadmat
from scipy.sparse import csc_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'gui'))
from hd_baseline_viewer.rf_dataset import load_rf_maps
from hd_baseline_viewer.response import ResponseView
from hd_baseline_viewer.plotting import white_style, white_axis, draw_response, draw_saved_baseline


def reference_presentations(data_root, session, rf):
    session_dir = data_root / f'260827_{session}'
    trials = loadmat(session_dir / '260827.mat', simplify_cells=True)['trials']
    times = np.load(session_dir / 'data/on_list_times.npy').reshape(-1)
    x = np.array([trial['Square_PositionX'] for trial in trials])
    y = np.array([trial['Square_PositionY'] for trial in trials])
    on = np.array([trial['Square_Luminance'] == 1 for trial in trials])
    if session == 2:
        mask = ((x[:, None, None] == rf.x_positions[None, None, :]) &
                (y[:, None, None] == rf.y_positions[None, :, None]) & on[:, None, None])
    else:
        width = np.array([trial['Square_Size'] for trial in trials])
        screen_width = int(rf.metadata['screenSizePix'][0])
        px_per_deg = screen_width / rf.metadata['screenWidthDeg']
        width_pix = np.ceil(width * px_per_deg).astype(int)
        center_pix = (screen_width + 1) / 2 + x * px_per_deg
        first_pix = np.floor(center_pix - (width_pix - 1) / 2 + .5).astype(int)
        pixels = np.arange(1, screen_width + 1)
        footprint = ((pixels >= first_pix[:, None]) &
                     (pixels < (first_pix + width_pix)[:, None]) & on[:, None])
        # Count each trial once when any covered pixel overlaps the final 3-degree bin.
        mask = footprint.reshape(len(trials), rf.n_x, int(rf.metadata['pixelsPerBarBin'])).any(axis=2)[:, None, :]
    exposure = np.einsum('t,tyx->yx', np.diff(times), mask)
    np.testing.assert_allclose(exposure, rf.occupancy_time_s, rtol=0, atol=1e-9)
    return mask.sum(axis=0)


def load_references(data_root):
    references = []
    for session, filename in [(2, 'regular_unitsSpikeCounts_260827_2.rfmap'),
                              (3, 'regular_unitsSpikeCounts_260827_3_vertical_bar_pooled_bin3deg.rfmap')]:
        documents = load_rf_maps(data_root / f'260827_{session}/data/rfmapping/good/-100_400_1ms/ProbeA' / filename)
        references.append((session, documents, reference_presentations(data_root, session, documents[0])))
    return references


def reference_profile(rf, presentations):
    counts = ResponseView(rf).counts(0, 200).sum(axis=0)
    return counts / (presentations.sum(axis=0) * .2)


def verify(run, summary, raw, corrected, audit):
    source = Path(summary['sourceRun'])
    old_audit = loadmat(source / 'baseline_audit.mat', simplify_cells=True)
    old_raw = load_rf_maps(source / summary['rawFile'])
    tuning = json.loads(Path(summary['metadata']['sourceFile']).read_text())
    original_times = np.load(summary['sourceSpikeTimeFile'], mmap_mode='r')
    original_clusters = np.load(summary['sourceSpikeClusterFile'], mmap_mode='r')
    retained = np.load(run / summary['retainedSpikeFile'])
    kept_indices, removed_indices = retained['source_indices'], retained['removed_source_indices']
    np.testing.assert_array_equal(retained['spike_times'], original_times[kept_indices])
    np.testing.assert_array_equal(retained['spike_clusters'], original_clusters[kept_indices])
    assert np.all(np.diff(kept_indices) > 0) and np.all(np.diff(removed_indices) > 0)
    assert not np.intersect1d(kept_indices, removed_indices).size
    np.testing.assert_array_equal(np.sort(np.r_[kept_indices, removed_indices]),
                                  np.flatnonzero(np.isin(original_clusters, summary['unitIds'])))
    mask = audit['trialSpatialMask'].astype(bool)
    native_edges = np.array(tuning['angle_bin_edges_deg'])
    used_edges = np.array(audit['hdEdgesDeg'])
    occupancy = np.array(tuning['occupancy_time_s'])
    query_angles = (old_audit['onsetHdDeg'] + summary['metadata']['tuningHdOffsetDeg']) % 360
    expected_bins = np.digitize(query_angles, used_edges) - 1
    np.testing.assert_array_equal(expected_bins + 1, audit['onsetHdBin'])
    on_trials = np.flatnonzero(audit['luminance'] == 1)
    on_mask = csc_matrix(mask[on_trials], dtype=np.int64).T
    trial_edges = audit['trialEdges']
    for i, uid in enumerate(summary['unitIds']):
        np.testing.assert_array_equal(raw.by_unit_id(uid).spike_counts, old_raw.by_unit_id(uid).spike_counts)
        source_row = tuning['unit_id'].index(uid)
        source_counts = np.array(tuning['spike_counts'][source_row])
        expected_rates = []
        for lo, hi in zip(used_edges[:-1], used_edges[1:]):
            selected = (native_edges[:-1] >= lo) & (native_edges[:-1] < hi)
            expected_rates.append(source_counts[selected].sum() / occupancy[selected].sum())
        np.testing.assert_allclose(expected_rates, audit['baselineHz'][i], rtol=0, atol=1e-12)
        expected_hz = np.array(expected_rates)[expected_bins]
        np.testing.assert_array_equal(expected_hz, audit['trialBaselineHz'][i])
        rng = np.random.default_rng(np.random.SeedSequence([summary['metadata']['randomSeed'], uid]))
        draws = rng.poisson(expected_hz * np.diff(trial_edges))
        np.testing.assert_array_equal(draws, audit['poissonRequestedCounts'][i])
        source_spikes = original_times[original_clusters == uid]
        in_trials = (source_spikes >= trial_edges[0]) & (source_spikes < trial_edges[-1])
        np.testing.assert_array_equal(np.histogram(source_spikes[in_trials], trial_edges)[0], audit['observedTrialCounts'][i])
        dropped_times = original_times[removed_indices[original_clusters[removed_indices] == uid]]
        removed_per_trial = np.histogram(dropped_times, trial_edges)[0]
        np.testing.assert_array_equal(removed_per_trial, audit['removedTrialCounts'][i])
        np.testing.assert_array_equal(removed_per_trial, np.minimum(draws, audit['observedTrialCounts'][i]))
        rf = raw.by_unit_id(uid)
        remaining = corrected.by_unit_id(uid)
        spikes = retained['spike_times'][retained['spike_clusters'] == uid]
        event_counts = np.zeros((len(on_trials), rf.n_time_bins), dtype=np.int64)
        for j, trial in enumerate(on_trials):
            edges = trial_edges[trial] + rf.time_bin_edges_s
            left, right = np.searchsorted(spikes, edges[[0, -1]], side='left')
            event_counts[j] = np.histogram(spikes[left:right], edges)[0]
        expected_rf = (on_mask @ event_counts).reshape(remaining.spike_counts.shape)
        np.testing.assert_array_equal(remaining.spike_counts, expected_rf)
        assert np.all(remaining.spike_counts <= rf.spike_counts)
        assert remaining.metadata['responseUnits'] == 'spike_count'
        assert remaining.metadata['baselineCorrection']['enabled']
        assert np.issubdtype(remaining.spike_counts.dtype, np.integer)
        print(f'Verified unit {uid}: saved spike identities and RF counts', flush=True)
    for source_input in summary['inputs']:
        assert hashlib.sha256(Path(source_input['path']).read_bytes()).hexdigest() == source_input['sha256']
    result = dict(units=len(raw), cachedRawCountsExact=True, mergedTuningMatchesSavedCountsAndDwell=True,
                  calibrationAndCircularLookupMatch=True, seededPoissonDrawsMatch=True,
                  physicalSpikePartitionExact=True, removedCountsMatchPerTrial=True,
                  observedTrialCountsMatch=True,
                  retainedSpikesReproduceRF=True, nonnegativeIntegerCounts=True,
                  inputsUnchanged=True, matlabRun=False)
    (run / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2), flush=True)


def comparison_page(ids, raw, corrected, audit, references, path):
    fig, axes = plt.subplots(len(ids), 4, figsize=(16, 2.5 * len(ids)), squeeze=False, facecolor='white')
    for row, uid in enumerate(ids):
        for ax in axes[row]:
            white_axis(ax)
        for col, (session, documents, presentations) in enumerate(references):
            rf = documents.by_unit_id(uid)
            axes[row, col].step(rf.x_positions, reference_profile(rf, presentations), where='mid', color='#526775', lw=1.2)
            axes[row, col].set(xlim=(-180, 180), ylim=(0, None), ylabel='Firing rate (Hz)', title=f'Unit {uid} | S{session} existing RF')
        rf = raw.by_unit_id(uid)
        residual = corrected.by_unit_id(uid)
        before = ResponseView(rf).window(0, 200, 'rate')[0]
        after = ResponseView(residual).window(0, 200, 'rate')[0]
        ax = axes[row, 2]
        for values, name, color in [(before, 'Raw', '#82909b'), (before - after, 'Removed', '#c0843e'), (after, 'Remaining', '#195da6')]:
            ax.step(rf.x_positions, values, where='mid', color=color, label=name, lw=1.3)
        ax.axhline(0, color='#17202b', lw=.6)
        ax.set(xlim=(-180, 180), ylim=(0, None), ylabel='Firing rate (Hz)', title=f'Unit {uid} | S10 Poisson spike removal')
        ax.legend(fontsize=7, ncol=3, facecolor='white', framealpha=1)
        i = int(np.flatnonzero(audit['unitPool'] == uid)[0])
        x_native = (audit['nativeHdEdgesDeg'][:-1] + audit['nativeHdEdgesDeg'][1:]) / 2
        x_used = (audit['hdEdgesDeg'][:-1] + audit['hdEdgesDeg'][1:]) / 2
        axes[row, 3].step(x_native, audit['nativeBaselineHz'][i], where='mid', color='#b8bec4', lw=.65)
        axes[row, 3].step(x_used, audit['baselineHz'][i], where='mid', color='#195da6', lw=1.4)
        axes[row, 3].set(xlim=(0, 360), ylim=(0, None), ylabel='Hz', title=f'Unit {uid} | S9 TC: native 2° / used 12°')
        rate_max = max(ax.get_ylim()[1] for ax in axes[row, :3])
        for ax in axes[row, :3]:
            ax.set_ylim(0, rate_max)
    for col in range(3):
        axes[-1, col].set_xlabel('RF azimuth (degrees)')
    axes[-1, 3].set_xlabel('Saved tuning HD (degrees)')
    fig.suptitle(f"Known RF units: 0–200 ms | trial-onset HD → Poisson spike removal | seed {int(audit['randomSeed'])}", fontsize=15, y=.992)
    fig.tight_layout(rect=(0, .025, 1, .97), h_pad=1.8)
    fig.text(.5, .01, 'S2/S3/S10: spikes in 0–200 ms / (qualifying presentations × 0.2 s). Same rate scale within each row; S2 elevations pooled.', ha='center', fontsize=9)
    fig.savefig(path, dpi=150, facecolor='white', transparent=False)
    plt.close(fig)


def trial_removal_example(run, summary, audit, uid):
    original_times = np.load(summary['sourceSpikeTimeFile'], mmap_mode='r')
    original_clusters = np.load(summary['sourceSpikeClusterFile'], mmap_mode='r')
    saved = np.load(run / summary['retainedSpikeFile'])
    kept = saved['spike_times'][saved['spike_clusters'] == uid]
    dropped_ids = saved['removed_source_indices']
    dropped = original_times[dropped_ids[original_clusters[dropped_ids] == uid]]
    unit = summary['unitIds'].index(uid)
    on = np.flatnonzero(audit['luminance'] == 1)
    ordered = on[np.argsort(audit['tuningLookupDeg'][on])]
    selected = ordered[np.linspace(0, len(ordered) - 1, 18, dtype=int)]
    fig, axes = plt.subplots(1, 2, figsize=(13, 9), facecolor='white', gridspec_kw={'width_ratios': [2.5, 1]})
    for ax in axes:
        white_axis(ax)
    labels, rows = [], []
    for y, trial in enumerate(selected):
        lo, hi = audit['trialEdges'][trial:trial + 2]
        hd = audit['tuningLookupDeg'][trial]
        rate = audit['trialBaselineHz'][unit, trial]
        observed, requested, removed = [int(audit[key][unit, trial]) for key in
                                       ['observedTrialCounts', 'poissonRequestedCounts', 'removedTrialCounts']]
        labels.append(f'Trial {trial + 1} | HD {hd:.2f}° | {rate:.1f} Hz')
        for times, color, label in [(kept, '#195da6', 'Retained'), (dropped, '#c0843e', 'Removed')]:
            left, right = np.searchsorted(times, [lo, hi], side='left')
            x = (times[left:right] - lo) * 1000
            axes[0].scatter(x, np.full(len(x), y), marker='|', s=110, color=color, label=label if y == 0 else None)
        axes[0].plot([(hi - lo) * 1000] * 2, [y - .3, y + .3], color='#b7bec5', lw=.7)
        axes[1].barh(y, observed, height=.65, facecolor='white', edgecolor='#62717d', label='Observed N' if y == 0 else None)
        axes[1].barh(y, removed, height=.65, color='#c0843e', alpha=.75, label='Removed' if y == 0 else None)
        axes[1].scatter(requested, y, marker='|', s=100, color='#17202b', label='Poisson K' if y == 0 else None)
        rows.append([uid, trial + 1, lo, hi, hd, rate, rate * (hi - lo), observed, requested, removed, observed - removed])
    axes[0].set(yticks=np.arange(len(selected)), yticklabels=labels, xlim=(0, 110), xlabel='Time from this trial onset (ms)')
    axes[1].set(yticks=[], xlabel='Spike count')
    for col, ax in enumerate(axes):
        ax.set_ylim(len(selected) - .4, -.6)
        ax.legend(loc='upper left', bbox_to_anchor=(0, -.10), framealpha=1, facecolor='white', ncol=2 if col == 0 else 1, fontsize=9)
    fig.suptitle(f'Unit {uid}: onset allocentric HD → Poisson draw → removal of existing spikes', fontsize=14)
    fig.subplots_adjust(left=.30, right=.97, bottom=.18, top=.93, wspace=.2)
    fig.savefig(run / 'trial_removal_example.png', dpi=150, facecolor='white', transparent=False)
    plt.close(fig)
    with (run / 'trial_removal_example.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['unit_id', 'trial_1based', 'onset_s', 'next_onset_s', 'allocentric_hd_deg', 'tc_rate_hz',
                         'poisson_mean', 'observed_spikes', 'poisson_draw', 'removed_spikes', 'remaining_spikes'])
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('--data-root', type=Path, required=True)
    args = parser.parse_args()
    run = args.run
    summary = json.loads((run / 'summary.json').read_text())
    raw = load_rf_maps(run / summary['rawFile'])
    corrected = load_rf_maps(run / summary['correctedFile'])
    audit = loadmat(run / 'baseline_audit.mat', simplify_cells=True)
    verify(run, summary, raw, corrected, audit)
    references = load_references(args.data_root)
    white_style()
    trial_removal_example(run, summary, audit, 243)
    ids = summary['unitIds']
    for first in range(0, len(ids), 5):
        comparison_page(ids[first:first + 5], raw, corrected, audit, references, run / f'known_rf_comparison_{first // 5 + 1}.png')
    comparison_page([123, 135, 243, 261], raw, corrected, audit, references, run / 'rf_comparison.png')
    rows = []
    for uid in ids:
        rf = raw.by_unit_id(uid)
        before = ResponseView(rf).window(0, 200, 'rate')[0]
        after = ResponseView(corrected.by_unit_id(uid)).window(0, 200, 'rate')[0]
        i = ids.index(uid)
        rows.append([uid, rf.x_positions[np.argmax(before)], before.max(), rf.x_positions[np.argmax(after)], after.max(),
                     np.average(before - after, weights=rf.presentation_counts[0]), int(audit['observedTrialCounts'][i].sum()),
                     int(audit['poissonRequestedCounts'][i].sum()), int(audit['removedTrialCounts'][i].sum())])
    with (run / 'rf_metrics_0_200ms.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['unit_id', 'raw_peak_deg', 'raw_peak_hz', 'remaining_peak_deg', 'remaining_peak_hz',
                         'mean_removed_rate_hz', 'observed_trial_spikes', 'poisson_requested_spikes', 'removed_trial_spikes'])
        writer.writerows(rows)
    fig = plt.figure(figsize=(12, 8), facecolor='white')
    draw_response(fig, corrected.by_unit_id(243), 0, 200, 10, 'rate', 15)
    fig.savefig(run / 'remaining_response.png', dpi=150, facecolor='white', transparent=False)
    draw_saved_baseline(fig, audit, ids.index(243))
    fig.savefig(run / 'baseline_curve.png', dpi=150, facecolor='white', transparent=False)
    plt.close(fig)
    print(f'Saved comparisons and metrics: {run}', flush=True)


if __name__ == '__main__':
    main()
