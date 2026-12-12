"""Certify the predeclared holdout full shells without reading selector results.

Run python3 experiments/ramified_flag_holdout_reference.py from the repo root.
"""

import hashlib
import json
from pathlib import Path
import subprocess

from acquisition_corpus import shell_diagnostics, solve_truth


HERE = Path(__file__).resolve().parent


def main():
    manifest = json.loads((HERE / 'ramified_flag_holdout_manifest.json').read_text())
    for name, expected in manifest['source_sha256'].items():
        actual = hashlib.sha256((HERE.parent / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f'Frozen file hash mismatch: {name}')
    cases = json.loads((HERE / 'ramified_flag_holdout_corpus.json').read_text())
    inputs = json.loads((HERE / 'ramified_flag_holdout_inputs.json').read_text())
    if [case['id'] for case in cases] != manifest['case_ids']:
        raise ValueError('Frozen case IDs or order differ')
    if inputs != [{'id': c['id'], 'G': c['gram'], 'J': c['action']} for c in cases]:
        raise ValueError('Frozen public matrices differ from reference corpus')
    print(f"Verified {len(manifest['source_sha256'])} frozen hashes, {len(cases)} inputs.", flush=True)

    rows = []
    for case in cases:
        try:
            row = solve_truth(case, node_limit=manifest['reference_node_limit'],
                              timeout=manifest['reference_timeout_seconds'])
            row.update(shell_diagnostics(case, row['minima']))
            print(case['id'], row['minimum'], len(row['minima']), row['enumeration_nodes'],
                  row['q0_orbit_counts'], flush=True)
        except (RuntimeError, subprocess.TimeoutExpired) as exc:
            row = {'censored': str(exc)}
            print(case['id'], row, flush=True)
        rows.append({'id': case['id'], **row})
    output = HERE / 'ramified_flag_holdout_truth.json'
    output.write_text(json.dumps(rows) + '\n')


if __name__ == '__main__':
    main()
