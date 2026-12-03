# Project Instructions

- Do not add defensive or fallback coding in this project.
- Do not add default `nargin` guards, fallback paths, automatic file discovery, or silent recovery behavior unless the user explicitly asks for it.
- Keep code direct and session-specific when editing these MATLAB scripts.

## RFmapping head direction

- `data/hd_trials_times.npy` stores one offset per VS trial in screen pixels (960 pixels per revolution). New files use clockwise-positive HD with the VS zero. Apply no additive offset.
- Some archived NPYs store counterclockwise angles. `Utils/RFmapping_legacy_hd.tsv` identifies those exports by file content. Normalize HD to clockwise before computing `VS - HD`; the old positive-offset rule applies only to counterclockwise exports.
- FM uses the saved centered XY in the same length units as the screen radius. Under the shared zero, Motive +X is VS +X and Motive −Y is VS +Y. Pass both VS edges and clockwise HD to `bearing.m` once.
