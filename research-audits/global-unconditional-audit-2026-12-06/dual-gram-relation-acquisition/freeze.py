"""Construct and seal once, only after pre-execution source review."""
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parent
FILES=['PROTOCOL.md','PROPOSAL.md','build_panel.py','arithmetic.py','solver.py',
       'family_selector.py','case_worker.py','run_panel.py','run_once.py','freeze.py',
       'check_independent.py','panel.json','provenance.json',
       '../slope-family-selector/solver.py','../slope-family-selector/check_independent.py']


def main():
    assert not (ROOT/'freeze.json').exists() and not (ROOT/'run').exists()
    started=time.monotonic()
    from build_panel import build
    build()
    hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in FILES}
    data=dict(sha256=hashes,fixture_and_hash_seconds=time.monotonic()-started,
              interpreter=sys.executable,source_review_required_before_execution=True)
    with (ROOT/'freeze.json').open('x') as out:json.dump(data,out,indent=2);out.write('\n')
    print(json.dumps(dict(files=len(hashes),fixture_and_hash_seconds=data['fixture_and_hash_seconds'])))


if __name__=='__main__':main()
