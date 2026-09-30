"""Remove spikes per trial using its onset allocentric HD and a saved Poisson rate."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys
import time

import numpy as np
from scipy.io import loadmat, savemat
from scipy.sparse import csc_matrix

from poisson_removal import remove_trial_spikes, event_spike_counts

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'gui'))
from hd_baseline_viewer.response import RAW_FILENAME


def prepare_tuning(tuning, fine_resolution, rf_bin_width_deg):
    edges = np.asarray(tuning['angle_bin_edges_deg'])
    occupancy = np.asarray(tuning['occupancy_time_s'])
    rates = np.asarray(tuning['firing_rate_hz'], dtype=float)
    if fine_resolution:
        return rates, edges, occupancy
    source_width = edges[1] - edges[0]
    group = int(round(rf_bin_width_deg / source_width))
    n_bins = int(round(360 / rf_bin_width_deg))
    counts = np.asarray(tuning['spike_counts']).reshape(len(rates), n_bins, group).sum(axis=2)
    occupancy = occupancy.reshape(n_bins, group).sum(axis=1)
    return counts / occupancy[None, :], edges[::group], occupancy


def tuning_lookup(tuning, rates, edges, unit_ids, onset_hd_deg, offset_deg):
    rows = {int(uid): i for i, uid in enumerate(tuning['unit_id'])}
    rates = rates[[rows[int(uid)] for uid in unit_ids]]
    angles = (onset_hd_deg + offset_deg) % 360
    bins = np.searchsorted(edges, angles, side='right') - 1
    return rates, angles, bins, rates[:, bins]


def trial_mask(trials, position, onset_hd_deg, calibration, params, y_positions):
    centers = np.array([t['Square_PositionX'] for t in trials])
    widths = np.array([t['Square_Size'] for t in trials])
    height = np.array([t['Square_PositionY'] for t in trials])
    on = np.array([t['Square_Luminance'] == 1 for t in trials])
    zero = calibration['screen_center']
    radius = calibration['screen_diamter'] / 2
    world_hd = onset_hd_deg + zero

    def rf_bearing(edge):
        theta = np.deg2rad(zero - edge)
        world_bearing = np.rad2deg(np.arctan2(radius * np.sin(theta) - position[:, 1],
                                             radius * np.cos(theta) - position[:, 0]))
        return -((world_bearing - world_hd + 180) % 360 - 180)

    left = rf_bearing(centers - widths / 2)
    right = rf_bearing(centers + widths / 2)
    ego_width = (right - left) % 360
    screen_pixels = int(params['screenWidthPix'])
    pixels_per_degree = screen_pixels / params['screenDeg']
    center_pixels = (left + ego_width / 2 + params['screenDeg'] / 2) * pixels_per_degree
    delta = (np.arange(screen_pixels)[None, :] - center_pixels[:, None] + screen_pixels / 2) % screen_pixels - screen_pixels / 2
    half_width = ego_width[:, None] * pixels_per_degree / 2
    covered = (delta >= -half_width) & (delta < half_width)
    if not params['fineResolution']:
        n_x = int(params['screenDeg'] / widths[0])
        covered = covered.reshape(len(trials), n_x, screen_pixels // n_x).any(axis=2)
    return np.stack([covered & (on & (height == y))[:, None] for y in y_positions], axis=1)


def write_rf(path, payload, counts):
    payload = dict(payload, unitsSpikeCounts=counts.tolist(), unitsSpikeCountsSize=list(counts.shape))
    path.write_text(json.dumps(payload, separators=(',', ':'), allow_nan=False))
    presentations = np.asarray(payload['stimulusPresentationCounts']).reshape(counts.shape[1:3])
    duration = np.diff(np.asarray(payload['timeBinEdges'])[[0, -1]])[0]
    with path.with_suffix('.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['unit_id', 'row', 'col', 'rf_value', 'presentation_count', 'mean_rate_hz', 'response_units'])
        for i, uid in enumerate(payload['unitPool']):
            for y, x in np.ndindex(counts.shape[1:3]):
                value = counts[i, y, x].sum()
                writer.writerow([uid, y + 1, x + 1, value, presentations[y, x],
                                 value / (presentations[y, x] * duration), payload['responseUnits']])


def run(args):
    started = time.perf_counter()
    audit_path = args.source_run / 'baseline_audit.mat'
    raw_path = args.source_run / RAW_FILENAME
    audit = loadmat(audit_path, simplify_cells=True)
    params = audit['params']
    session = f"{params['date']}_{int(params['session'])}"
    session_dir = args.data_root / session
    tuning_path = args.data_root / f"{params['date']}_{args.free_moving_session}" / 'data' / 'tuning_curves' / f"Probe{params['probe']}" / 'tuning_curves.tc'
    tuning = json.loads(tuning_path.read_text())
    raw = json.loads(raw_path.read_text())
    labels = np.load(args.rf_unit_list)
    requested_ids = labels[labels[:, 0] == params['probe'], 1].astype(int)
    raw_ids = np.asarray(raw['unitPool']).ravel()
    unit_ids = np.intersect1d(requested_ids, raw_ids)
    excluded_ids = np.setdiff1d(requested_ids, raw_ids)
    rows = {int(uid): i for i, uid in enumerate(raw_ids)}
    counts = np.asarray(raw.pop('unitsSpikeCounts')).reshape(raw['unitsSpikeCountsSize'])
    counts = counts[[rows[int(uid)] for uid in unit_ids]]
    raw['unitPool'] = unit_ids.tolist()
    calibration_path = session_dir / f"{params['date']}.calib"
    calibration = json.loads(calibration_path.read_text())
    # The saved curve bins head_direction_deg directly; RF onset HD has the screen zero removed.
    offset_deg = calibration['screen_center']
    rates, hd_edges, hd_occupancy = prepare_tuning(tuning, params['fineResolution'], np.diff(raw['xPositions'])[0])
    baseline_hz, lookup_deg, lookup_bin, trial_hz = tuning_lookup(tuning, rates, hd_edges, unit_ids, audit['onsetHdDeg'], offset_deg)
    trials_path = session_dir / f"{params['date']}.mat"
    position_path = session_dir / 'data' / 'position_trials_time.npy'
    trials = loadmat(trials_path, simplify_cells=True)['trials']
    mask = trial_mask(trials, np.load(position_path), audit['onsetHdDeg'], calibration, params, np.atleast_1d(raw['yPositions']))
    presentations = mask.sum(axis=0)
    occupancy = np.einsum('t,tyx->yx', np.diff(audit['trialEdges']), mask)
    np.testing.assert_array_equal(presentations.ravel(), np.asarray(raw['stimulusPresentationCounts']).ravel())
    np.testing.assert_allclose(occupancy.ravel(), np.asarray(raw['occupancyTimeSec']).ravel(), rtol=0, atol=1e-9)
    spike_time_path = session_dir / 'data' / f"probe{params['probe']}" / 'adc_spike_time.npy'
    spike_cluster_path = session_dir / 'kilosort' / f"Probe{params['probe']}" / f"kilosort_{int(params['session'])}" / 'spike_clusters.npy'
    spike_times = np.load(spike_time_path, mmap_mode='r')
    spike_clusters = np.load(spike_cluster_path, mmap_mode='r')
    on_trials = np.flatnonzero(audit['luminance'] == 1)
    absolute_edges = audit['trialEdges'][on_trials, None] + np.asarray(raw['timeBinEdges'])[None, :]
    on_mask = csc_matrix(mask[on_trials].reshape(len(on_trials), -1), dtype=np.int64).T
    corrected = np.zeros_like(counts)
    observed_counts = np.zeros((len(unit_ids), len(trials)), dtype=np.int64)
    poisson_counts = np.zeros_like(observed_counts)
    removed_counts = np.zeros_like(observed_counts)
    retained_indices, removed_indices = [], []
    for i, uid in enumerate(unit_ids):
        source_indices = np.flatnonzero(spike_clusters == uid)
        unit_spikes = spike_times[source_indices]
        keep, observed, requested, removed = remove_trial_spikes(unit_spikes, audit['trialEdges'], trial_hz[i], args.seed, int(uid))
        observed_counts[i], poisson_counts[i], removed_counts[i] = observed, requested, removed
        reconstructed = (on_mask @ event_spike_counts(unit_spikes, absolute_edges)).reshape(counts.shape[1:])
        np.testing.assert_array_equal(reconstructed, counts[i])
        corrected[i] = (on_mask @ event_spike_counts(unit_spikes[keep], absolute_edges)).reshape(counts.shape[1:])
        retained_indices.append(source_indices[keep])
        removed_indices.append(source_indices[~keep])
        print(f'Unit {uid}: removed {removed.sum()} / {observed.sum()} spikes within real trial intervals', flush=True)

    metadata = dict(method='onset_hd_poisson_spike_removal', sourceSessions=[args.free_moving_session],
                    sourceFile=str(tuning_path.resolve()), sourceMetadata=tuning['metadata'],
                    hdBinWidthDeg=float(np.diff(hd_edges)[0]),
                    sourceHdBinWidthDeg=float(np.diff(tuning['angle_bin_edges_deg'])[0]),
                    fineResolution=bool(params['fineResolution']),
                    tcAggregation='native_saved_rates' if params['fineResolution'] else 'sum_spikes_over_sum_dwell',
                    hdLookup='trial_onset', tuningHdOffsetDeg=offset_deg,
                    angleConversion='mod(rf_onset_hd_deg + screen_center_deg, 360)',
                    removalInterval='each_actual_trial_onset_to_next_onset_left_closed_right_open',
                    poissonMean='TC_Hz(allocentric_HD_at_onset) * actual_trial_duration_seconds',
                    removalCount='min(Poisson_draw, observed_trial_spike_count)',
                    spikeSelection='uniform_without_replacement_within_trial',
                    outsideTrialSupport='spikes_unchanged',
                    overlapPolicy='one_retained_spike_train_shared_by_all_RF_windows',
                    randomSeed=args.seed, randomGenerator='PCG64_SeedSequence_seed_unitId', numpyVersion=np.__version__,
                    smoothing='none', enabled=True)
    corrected_name = f'regular_{session}free_moving_hd_poisson_s{args.free_moving_session}.rfmap'
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=False)
    write_rf(output / RAW_FILENAME, dict(raw, baselineCorrection=dict(metadata, enabled=False)), counts)
    write_rf(output / corrected_name, dict(raw, baselineCorrection=metadata, responseUnits='spike_count'), corrected)
    retained_indices = np.sort(np.concatenate(retained_indices))
    removed_indices = np.sort(np.concatenate(removed_indices))
    np.savez_compressed(output / 'retained_spikes.npz', spike_times=spike_times[retained_indices],
                        spike_clusters=spike_clusters[retained_indices], source_indices=retained_indices,
                        removed_source_indices=removed_indices)
    savemat(output / 'baseline_audit.mat', dict(unitPool=unit_ids, baselineHz=baseline_hz,
            trialBaselineHz=trial_hz, hdEdgesDeg=hd_edges,
            sourceOccupancySec=hd_occupancy, onsetHdDeg=audit['onsetHdDeg'],
            nativeHdEdgesDeg=tuning['angle_bin_edges_deg'],
            nativeBaselineHz=np.asarray(tuning['firing_rate_hz'])[[tuning['unit_id'].index(int(uid)) for uid in unit_ids]],
            tuningLookupDeg=lookup_deg, onsetHdBin=lookup_bin + 1,
            observedTrialCounts=observed_counts, poissonRequestedCounts=poisson_counts,
            removedTrialCounts=removed_counts, randomSeed=args.seed,
            trialSpatialMask=mask, trialEdges=audit['trialEdges'], luminance=audit['luminance'],
            stimulusPresentationCounts=presentations, occupancyTimeSec=occupancy,
            freeMovingSession=args.free_moving_session), do_compression=True)
    with (output / 'selected_units.csv').open('w') as stream:
        writer = csv.writer(stream);writer.writerow(['probe', 'unit_id', 'included', 'reason'])
        for uid in requested_ids:
            writer.writerow([params['probe'], uid, int(uid in unit_ids),
                             'saved RF-positive selection' if uid in unit_ids else 'absent from cached session10 raw RF'])
    paths = [raw_path, audit_path, args.rf_unit_list, tuning_path, calibration_path, trials_path, position_path,
             spike_time_path, spike_cluster_path]
    inputs = [dict(path=str(p.resolve()), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in paths]
    summary = dict(units=len(unit_ids), unitIds=unit_ids.tolist(), excludedUnitIds=excluded_ids.tolist(),
                   rfUnitList=str(args.rf_unit_list.resolve()), sourceRun=str(args.source_run.resolve()),
                   rawFile=RAW_FILENAME, correctedFile=corrected_name, metadata=metadata,
                   sourceSpikeTimeFile=str(spike_time_path.resolve()), sourceSpikeClusterFile=str(spike_cluster_path.resolve()),
                   reusedRawRF=True, regeneratedMatlab=False, inputs=inputs,
                   onTrials=int(np.count_nonzero(audit['luminance'] == 1)),
                   originalTrialSpikes=int(observed_counts.sum()), poissonRequestedSpikes=int(poisson_counts.sum()),
                   removedTrialSpikes=int(removed_counts.sum()),
                   trialsWithRequestAboveObserved=int(np.count_nonzero(poisson_counts > observed_counts)),
                   retainedSpikeFile='retained_spikes.npz', elapsedSeconds=time.perf_counter() - started)
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    (ROOT / 'qa' / 'latest_run.txt').write_text(str(output.resolve()) + '\n')
    print(json.dumps({k: summary[k] for k in ['units', 'unitIds', 'excludedUnitIds', 'elapsedSeconds']}, indent=2))
    print(f'OUTPUT_DIR={output.resolve()}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-run', type=Path, required=True, help='Existing raw RF and baseline_audit.mat directory')
    parser.add_argument('--data-root', type=Path, required=True, help='Recording date directory, or its explicit local input copy')
    parser.add_argument('--free-moving-session', type=int, required=True, help='Session containing the saved tuning_curves.tc; coarse RF merges its saved counts and dwell time to the RF bin width')
    parser.add_argument('--rf-unit-list', type=Path, required=True, help='Existing data/units_with_rf.npy')
    parser.add_argument('--seed', type=int, required=True, help='Reproducible Poisson and spike-selection seed')
    parser.add_argument('--output-dir', type=Path, required=True)
    run(parser.parse_args())


if __name__ == '__main__':
    main()
