# Per-trial Poisson removal validation (September 13)

Current run: `runs/260827_10_ProbeA_s9_poisson_tc12_rf19_seed0_20260913`.
The correction reads allocentric HD at every real trial onset, looks up the
saved session 9 TC (merged from 2° to 12°), draws a Poisson count for the actual
trial duration, and randomly removes that many available spikes. It uses
seed 0 with a separate random stream per unit.

| Check | Result |
| --- | --- |
| Trial support | All 12,000 ON/grey intervals, each `[onset, next onset)` |
| Units | Same 19 RF-positive units; session 2/3 RFs reused as references |
| Original trial spikes | 409,955 |
| Poisson requests | 395,560 |
| Actual removed spikes | 204,164; requests are capped by available spikes per trial |
| Poisson generation | Saved requests reproduce exactly from onset TC rate × duration and seed |
| Spike identities | Retained and removed source indices are unique, disjoint and partition the selected input spikes |
| RF counts | Independent histograms of the saved retained spike train reproduce every output RF count |
| Overlap | All RF windows use the same retained spike train; each physical spike is removed at most once |
| Data meaning | Nonnegative integer remaining-spike counts; rates in Hz |
| S2/S3 comparison rates | 0–200 ms counts / (qualifying presentations × 0.2 s), no peak normalization; trial masks reproduce existing exposure, and all 19 units' rates checked |
| Actual Mac GUI | Corrected/raw count and rate exports match the arrays; Poisson labels and native/merged TC display verified |
| Python tests | 16 passed, including interval boundaries, repeated timestamps, overdraw, seed repeatability and overlapping windows |
| Source integrity | Original inputs read-only; 31 MATLAB source hashes unchanged; no MATLAB execution |

The run contains `validation.json`, `source_integrity.json`, per-trial audits
in `baseline_audit.mat`, and source spike identities in `retained_spikes.npz`.
`comparison_fr_validation.json` records the S2/S3 presentation counts and rates.
Only the five comparison figures were regenerated for the FR display change;
all 16 existing non-image result files remained byte-identical.

## Previous deterministic saved-TC validation

Previous run: `runs/260827_10_ProbeA_s9_saved_tc12_rf19_20260913`.
The following checks describe the superseded deterministic rate subtraction.

| Check | Result |
| --- | --- |
| Existing RF selection | 19 of 20 session 2 RF-positive units; 436 absent from session 10 raw RF |
| TC source | Session 9 saved `tuning_curves.tc`, 180 native 2° bins |
| Coarse resolution | `fineResolution=false`; six TC bins merged per 12° RF bin using summed spikes / summed dwell |
| Angle alignment | Saved occupancy exactly matches raw HD histogram; lookup adds the RF calibration zero of 2.561776° |
| Raw result | Exact equality with the cached raw RF for all 19 units |
| Subtraction | Independent per-trial sums match the corrected arrays |
| Spatial mask | Reproduces the previous correction to 6.40 × 10⁻¹⁴ counts; occupancy and presentations agree |
| Python tests | 13 passed, including merged-bin weighting, fine TC preservation, circular lookup and unit identity |
| Actual Mac GUI | Raw/corrected switching and rate/count CSV exports match; native and merged TC curves render |
| Plot background | All 9 exported PNGs are fully opaque with white backgrounds; GUI figure/axes colors also checked |
| MATLAB | No execution; all 31 original/project-private MATLAB source hashes unchanged |

The run contains `validation.json`, `gui_validation.json` and
`source_integrity.json`. In the 0–200 ms window, units 111, 123, 124, 147, 233
and 243 have negative residuals in all 30 spatial bins. Residuals are retained
without clipping or adding a fitted session offset. The reference plots use
the already-generated session 2 and session 3 RFs; they do not rerun RF detection.

## Previous pooled-baseline validation (September 11)

Validated run: `runs/260827_10_ProbeA_20260911_111148_314`.
The checks below apply only to that earlier pooled-baseline run.

| Check | Result |
| --- | --- |
| Selection | 156 units present in session10 spikes, from 159 good labels |
| Good labels without session10 spikes | 5, 376, 436; same exclusions as the original pipeline |
| Response tensor | 156 units × 1 elevation × 30 azimuth bins × 500 time bins |
| Raw result against existing RF | Exact elementwise equality for all 156 units |
| Baseline disabled, full recording rerun | Both responses exactly equal the original raw counts |
| Baseline spike counts | Exact agreement with independent Python reconstruction from ADC, HD and spike inputs |
| Baseline dwell and Hz | Independent numerical agreement for both sessions and all HD bins |
| Trial baseline lookup | All 12,000 saved onset-HD lookups agree; 6,000 ON trials contribute to RF |
| Onset-HD alignment | Maximum circular error 0.0000219851 degrees |
| Session9 baseline exposure | 1201.764646 seconds |
| Session10 late-grey exposure | 539.896569 seconds, across 200 blocks after 300 ms exclusion |
| Minimum pooled 12°-bin exposure | 28.138588 seconds; all 30 bins have coverage |
| Subtraction before spatial aggregation | Maximum numerical discrepancy 9.06 × 10⁻¹⁴ counts |
| MATLAB scientific checks | 13 checks passed, including boundaries, pooling, fractional/negative counts and disabled subtraction |
| Python response tests | 10 tests passed |
| CSV maps | Unit/cell mapping, full-window sums, presentation counts, rate denominator and response labels verified |
| Real remote Tk viewer | Loaded actual files, switched Raw/Corrected, changed time windows and temporal bin width |
| GUI CSV exports | Signed fractional counts and ΔHz match in-memory values; raw counts remain nonnegative integers |
| GUI image exports | Actual export callbacks passed; white opaque figure/axes, visible negative values, labels within canvas |
| Local Mac GUI | Window started successfully and loaded both sets of 156 units |
| PDF catalogs | 26 raw RF pages, 26 corrected RF pages, 27 baseline pages; all rendered and checked |
| Original source/input integrity | 25 local source hashes and 42 remote source/input hashes unchanged; remote sizes and mtimes unchanged |

Detailed records are in `qa/real_data_validation.json`,
`qa/baseline_disabled_validation.json`, `qa/gui_export_validation.json`,
`qa/local_gui_startup.json`, `qa/pdf_validation.json`,
`qa/source_integrity.json` and `qa/local_source_integrity.json`.
The validated run also contains its own `validation.json`.

The baseline intentionally pools different background conditions. All signed
residuals are retained; RF significance is not inferred from subtraction.
