# Version 2: correct the archived hash-map binding

The first frozen run failed in 0.343 seconds before acquiring the base or
constructing either graph. The archived `source_sha256` field is a mapping
of five filenames to hashes, not one solver hash. The archive and all five
frozen source hashes match; no historical source or result changed.

Keep `run.py`, `run_once.py`, `freeze.json`, `process.json` and stderr intact.
The sole semantic change in `run_v2.py` compares the archived map to the
complete frozen map. Output goes to `run_v2`, and the new one-shot runner
uses separate freeze/process/stdout/stderr files. The original mathematical
protocol and fixed inputs are unchanged. Freeze before one 30-second run.
Report both attempts and charge both elapsed times. Neither attempt reruns
the archived base or factor minimum search.
