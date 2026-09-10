# Project Instructions

- Do not add defensive or fallback coding in this project.
- Do not add default `nargin` guards, fallback paths, automatic file discovery, or silent recovery behavior unless the user explicitly asks for it.
- Keep code direct and session-specific when editing these MATLAB scripts.

## RFmapping head-direction offset note

- If RFmapping adds a switch/function to read `{base_dir}/data/hd_trials_times.npy`, treat that file as a one-dimensional per-trial head-direction offset already converted to pixels.
- The expected source convention is `head_direction_deg` calibrated, wrapped with modulo 360, then converted by `hd_deg / 360 * screenWidthPix`; the file length should match the trial count used by RFmapping.
- `bearing.m` uses world XY angles and returns `world_bearing - world_HD`; keep that convention inside the function.
- In `RFmapping_core_fm.m`, raw `Square_PositionX` uses the opposite RF angle direction. Convert each RF edge with `world_edge = calibration.screen_center - rf_edge`, recover `world_HD = hdOffsetPix / pxPerDeg + calibration.screen_center`, then negate the returned bearing to express it in RF angles. At the screen center this reduces to `ego_RF = wrap(stimulus_RF + calibrated_HD)`. This caller conversion was confirmed by the session 5 positive control and approved on 2026-09-08; do not reapply the previous blanket pixel-subtraction rule to these RF inputs.
