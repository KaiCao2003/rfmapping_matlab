# Session10 Poisson spike removal using a saved HD tuning curve

The current entrypoint is `scripts/correct_saved_tuning.py`. It reuses the
existing raw RF and onset-HD audit, reads the user-selected freely moving
session's `data/tuning_curves/ProbeA/tuning_curves.tc`, and reads the existing
synchronized spike times and cluster IDs. It removes spikes per real trial
and aggregates the remaining spike train into RFs in Python. MATLAB,
synchronization and tuning-curve generation are not run. Original inputs are
read-only; all changes are confined to this independent analysis folder.

## Current calculation

- `--free-moving-session 9` selects session 9's saved tuning curve.
- The source run's `fineResolution` determines TC resolution. Fine RF retains
  the native saved TC. Coarse RF merges native TC bins to the RF bin width by
  summing spike counts and dwell time, then dividing. This dataset uses six
  2-degree TC bins per 12-degree RF bin. No additional smoothing is applied.
- For this recording, saved TC occupancy exactly matches a histogram of
  session 9's `head_direction_deg % 360`. RF onset HD has the screen zero
  removed, so the lookup is `mod(onsetHdDeg + 2.561776, 360)`.
- For every real trial interval `[onset_i, onset_i+1)`, lookup
  `rate_i = TC_Hz(allocentric_HD_at_onset_i)` and sample
  `K_i ~ Poisson(rate_i * actual_trial_duration_i)`.
- Uniformly choose `min(K_i, observed_spikes_i)` existing spikes in that
  interval, without replacement, and remove them. The cap is recorded in the
  audit as requested versus removed counts. It cannot remove nonexistent spikes.
- Both ON and grey trial intervals use their own onset HD. Spikes outside
  the saved real trial support remain unchanged; this includes the first
  ON trial's 100-ms pre-onset edge of the RF window.
- `--seed 0` gives reproducible Poisson draws and spike choices. Each unit
  uses a separate `SeedSequence([seed, unit_id])`, so unit selection order
  does not affect its result.
- The single retained spike train is used for all overlapping -100 to 400 ms
  RF windows. Result arrays contain nonnegative integer spike counts; their
  rates are remaining Hz. Poisson sampling plus count capping is the requested
  removal rule, not identification of individual spikes' biological origins.
- Raw RF counts, response timing, geometric occupancy and RF coordinates are
  reused unchanged. The original Boolean spatial mask is reproduced from the
  saved stimulus and position inputs, with coverage checked against the raw RF.
- Testing uses session 2's saved `data/units_with_rf.npy`: 20 ProbeA units,
  of which 19 occur in the cached session 10 RF. Unit 436 has no session 10
  spikes and is excluded. Session 3 has an existing bar RF but no separate
  `units_with_rf.npy`; its existing RF is included as a visual reference.

## Run from existing data

On this Mac, the necessary input copies are in `qa/cached_inputs`:

```sh
cd /Volumes/ssd4.1/Matlab/hd_baseline_rf
bash scripts/run_analysis.sh \
  --source-run "$PWD/runs/260827_10_ProbeA_20260911_111148_314" \
  --data-root "$PWD/qa/cached_inputs" \
  --free-moving-session 9 \
  --rf-unit-list "$PWD/qa/cached_inputs/260827_2/data/units_with_rf.npy" \
  --seed 0 \
  --output-dir "$PWD/runs/NEW_RUN_NAME"
python3 scripts/report_saved_tuning.py runs/NEW_RUN_NAME \
  --data-root qa/cached_inputs
```

On hhw9l84, use the recording date directory
`/mnt/senzailab/Kai/#Recording/m19/260827` as `--data-root` and its session 2
unit list. Inputs are explicit; the script does not search for replacements.
Use a new output directory for each run.

The Poisson run is `runs/260827_10_ProbeA_s9_poisson_tc12_rf19_seed0_20260913`.
Its outputs include raw/corrected `.rfmap` and CSV files, `baseline_audit.mat`,
`selected_units.csv`, `summary.json`, `validation.json`, all 19 units in
`known_rf_comparison_1.png` through `_4.png`, and `rf_metrics_0_200ms.csv`.
`rf_comparison.png` shows four example units against the existing S2/S3 RFs.
S2, S3 and S10 comparisons show 0–200 ms firing rates, calculated as window
spikes divided by qualifying presentations × 0.2 s, with matching rate axes
within each unit. S2 pools elevations. S2/S3 presentation counts come from
the saved stimulus trials; their coverage reproduces the existing RF exposure.
`trial_removal_example.png` and `.csv` show unit 243's actual retained/removed
spikes in 18 ON trials spanning allocentric HD, alongside each Poisson draw.
`retained_spikes.npz` contains the retained spike times, cluster IDs, original
source indices, and removed source indices. `baseline_audit.mat` records
onset allocentric HD, TC rates, observed counts, Poisson requests and actual
removals for all 19 × 12,000 unit/trial pairs.
All plots use opaque white figures and axes with dark labels.

Successful correction updates `qa/latest_run.txt`; `launch_gui.command` opens
that run. The new GUI
reads the corrected filename and TC source from the run metadata. Its HD
baseline tab shows both the native saved TC and the merged curve actually
used for removal. The earlier deterministic and pooled-baseline runs remain
readable. The deterministic saved-TC result is retained in
`runs/260827_10_ProbeA_s9_saved_tc12_rf19_20260913` as a previous result.

## Previous pooled-baseline analysis (September 11)

The material below documents the previous calculation and its historical
validation. The MATLAB commands and old report scripts are for reproducing
that earlier result; the current `scripts/run_analysis.sh` uses the saved-data
Python workflow above.

# Historical session10 onset-HD baseline subtraction

This is a separate analysis and viewer directory. Original MATLAB sources,
the installed RF viewer, and all session inputs are read-only. Run artifacts
are always placed in a new timestamped directory under `runs/`.

## Validated dataset and calculation

- Recording: m19 / 260827 / session10 / ProbeA.
- The existing selection yields **156 units with spikes** from 159 good labels.
  Units **5, 376, 436** have no session10 spikes and are excluded by the original
  RF pipeline as well.
- 6,000 ON trials are mapped. The 6,000 grey slots form 200 continuous blocks.
- Baseline: all valid session9 camera-supported time plus session10 grey after
  removing each block's first 300 ms. Backgrounds differ and are intentionally
  pooled, as requested. No screen-state or session-specific intercept is fitted.
- 12-degree calibrated HD bins, no smoothing. For each unit and HD bin:
  `baseline_hz = (s9_spikes + s10_grey_spikes) / (s9_seconds + s10_grey_seconds)`.
- Both spikes and dwell time use exactly the same clipped frame intervals.
  HD is held constant from one complete camera low-interval midpoint to the
  next; neither recording boundary is extrapolated. The final incomplete low
  interval is excluded. The two sessions share the session10 calibration zero.
- Trial lookup uses the saved onset HD converted from pixels back to degrees.
  Subtraction occurs before the existing Boolean spatial mask is applied:
  `trial_count - baseline_hz(onset_hd) * bin_seconds`.
- Native response window: -100 to 400 ms in 1 ms bins. Onset HD stays fixed
  throughout this window. Adjacent stimulus responses and within-trial turns
  can still contribute to the measured response.
- Signed fractional residuals are preserved. Baseline subtraction alone does
  not establish an RF or remove other behavior/background effects.

## Run analysis (Linux / hhw9l84)

Edit the explicit values in `matlab/hd_baseline_params.m` inside this new
directory. The input root is `/mnt/senzailab/Kai/#Recording/m19/260827`.
All helper copies are private to the new MATLAB entrypoint.

```sh
cd /mnt/ssd4.1/Matlab/hd_baseline_rf
bash scripts/run_analysis.sh
```

The shell entry runs the MATLAB scientific checks, computes the full dataset,
compares raw arrays against the original result, independently reconstructs
the baseline in Python, and produces reports. It uses the existing remote
`~/.virtualenvs/rfmapping` for non-GUI Python work.

To run MATLAB directly, use explicit parameters:

```matlab
addpath('/mnt/ssd4.1/Matlab/hd_baseline_rf/matlab');
params = hd_baseline_params;
outputDir = run_hd_baseline_rf(params);
```

Setting `params.subtractBaseline=false` produces a fresh run where the second
response equals the raw counts; it never rewrites an earlier run. PDF
rendering is the separate `scripts/render_reports.py` step.

## Open the independent GUI

On this Mac, double-click **launch_gui.command**, or run:

```sh
/Volumes/ssd4.1/Matlab/hd_baseline_rf/launch_gui.command
```

It opens the run recorded in `qa/latest_run.txt`, starting with unit 243.
The complete corresponding `runs/` directory must be present locally.
Dependencies are listed in `gui/requirements.txt`; the current Mac has them.

For a different run or unit:

```sh
python3 /Volumes/ssd4.1/Matlab/hd_baseline_rf/gui/hd_baseline_gui.py \
  --run-dir /Volumes/ssd4.1/Matlab/hd_baseline_rf/runs/RUN_ID --unit 261
```

The GUI uses a private copy of the existing viewer's streaming RF model.
`gui/upstream/rfmapping_gui.py` records the original front-end source; the new
focused Python/Tk entrypoint adds signed RF, polar, temporal and baseline views.
It does not load or modify the existing GUI's preferences or installation.

- Switch between **Corrected / Raw**, **rate / count**, units, selected response
  window, and temporal display bin width. The full temporal axis remains visible.
- Click an RF cell to show its selected-azimuth trace.
- Open the **HD baseline** tab to compare session9, session10 late grey and the
  pooled curve for the current unit, with measured dwell time.
- The independent GUI uses Sum mode. Entropy, automatic RF classifications and
  a second temporal-baseline subtraction are deliberately absent.
- Rates in both new raw and corrected files use the same denominator:
  `presentation_count * selected_window_seconds`. Corrected rates are Delta Hz.
  This differs from dividing a 500 ms response by a ~100 ms stimulus duration.
- Unobserved cells are missing; negative residuals are measured values.
- Exports go to `gui_exports/` in the selected run. All figures and axes have
  an opaque white background and dark labels; residual maps use a zero-centered
  diverging color scale and traces retain their negative values.

On the remote graphical desktop, use `bash scripts/launch_gui_remote.sh`.
Its independent Tk runtime is `runtime/gui-python` (system Python 3.12 with
system scientific packages). The existing analysis environment is Python 3.14
without Tk; neither that environment nor the installed GUI was modified.

## Outputs and schema

Each new run includes:

- Raw and `_hd_baseline_s9_s10` `.rfmap` files and CSV maps.
- `baseline_audit.mat`: `unitPool`, `baselineHz [unit,HD]`,
  `trialBaselineHz [unit,all 12000 slots]`, `sourceSpikeCounts [unit,HD,source]`,
  `sourceOccupancySec [HD,source]`, trial/HD indices, grey intervals, coverage,
  parameters and alignment errors. Source order is `[9,10]`.
- `baseline_by_unit_hd.csv`: pooled and per-source counts/exposure per unit/HD.
- `raw_rf.pdf`, `hd_baseline_s9_s10_rf.pdf`: all 156 units; full -100 to 400 ms
  RF windows and 20 ms display-bin timelines, six units per page.
- `baseline_diagnostics.pdf`: population exposure/provenance and every unit's
  separate-source/pooled HD curves.
- `rf_comparison.png`: units 243 and 261 in the explicitly labeled 0-200 ms window.
- `summary.json` and `analysis.log`.

The corrected RF retains `unitsSpikeCounts [unit,y,x,time]` for structural
compatibility but identifies its meaning with
`responseUnits="baseline_subtracted_spike_count"`. Raw data remains
`responseUnits="spike_count"`. Both include `stimulusPresentationCounts`,
`baselineCorrection`, timing and geometric occupancy metadata. New signed
files are for this independent GUI; the original reader's raw-count checks
remain unchanged. No signed residual should be reinterpreted as a spike count
distribution or passed to a Poisson response fit.

## Verification

`qa/real_data_validation.json` records the raw-result equality and independent
baseline/units/rate checks. `qa/source_integrity.json` checks original input
and code hashes, sizes and modification times against the provenance manifest.
`qa/gui_smoke.json` and its screenshot record an actual Tk run with raw/corrected
switching, a changed time window and temporal bin size. `qa/pdf_validation.json`
records exported PDF pages and white-background checks.
`qa/gui_export_validation.json` checks the real Tk CSV/image export callbacks,
including signed fractional counts, Delta Hz, and fully opaque white images.

```sh
cd /mnt/ssd4.1/Matlab/hd_baseline_rf
~/.virtualenvs/rfmapping/bin/python -m pytest -q tests
matlab -batch "addpath('matlab'); test_hd_baseline"
~/.virtualenvs/rfmapping/bin/python scripts/verify_real_data.py "$(cat qa/latest_run.txt)"
python3 scripts/snapshot_inputs.py verify
xvfb-run -a runtime/gui-python/bin/python scripts/verify_gui_exports.py "$(cat qa/latest_run.txt)"
```

The `provenance/` manifest also records the original sources used for the copy.
Generated data, runtime caches, and QA artifacts are excluded from source control.
