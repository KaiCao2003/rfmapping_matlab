# Project Instructions

- Do not add defensive or fallback coding in this project.
- Do not add default `nargin` guards, fallback paths, automatic file discovery, or silent recovery behavior unless the user explicitly asks for it.
- Keep code direct and session-specific when editing these MATLAB scripts.

## RFmapping head-direction offset note

- If RFmapping adds a switch/function to read `{base_dir}/data/hd_trials_times.npy`, treat that file as a one-dimensional per-trial head-direction offset already converted to pixels.
- The expected source convention is `head_direction_deg` calibrated, wrapped with modulo 360, then converted by `hd_deg / 360 * screenWidthPix`; the file length should match the trial count used by RFmapping.
- For egocentric RF maps, keep the current transform direction: `mod(posXPix - hdOffsetPix, screenWidthPix)`. Clockwise rotation is already represented by the head-direction values changing over time; do not switch to `+ hdOffsetPix` unless the input is explicitly a rendered background scroll offset rather than head direction.
