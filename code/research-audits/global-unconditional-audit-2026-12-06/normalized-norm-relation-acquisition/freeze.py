"""One input copy and source seal, after source/checker review."""
import hashlib,json
from pathlib import Path
import sys,time
ROOT=Path(__file__).resolve().parent
LOCAL=['PROPOSAL.md','PROTOCOL.md','build_panel.py','dependencies.py','gaussian.py',
       'relative_bank.py','normalized_solver.py','record_io.py','case_worker.py','run_panel.py',
       'run_once.py','freeze.py','check_independent.py','panel.json','provenance.json']
OLD=['arithmetic.py','solver.py','family_selector.py','check_independent_v2.py',
     'panel.json','provenance.json','freeze.json','verifier_v2_freeze.json',
     'run/results.json','run/independent_results_v2.json']
FILES=LOCAL+['../dual-gram-relation-acquisition/'+f for f in OLD]+[
    '../slope-family-selector/solver.py','../slope-family-selector/check_independent.py']


def main():
    assert not (ROOT/'freeze.json').exists() and not (ROOT/'run').exists()
    started=time.monotonic()
    from build_panel import build
    build()
    hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in FILES}
    record=dict(sha256=hashes,fixture_and_hash_seconds=time.monotonic()-started,interpreter=sys.executable)
    with (ROOT/'freeze.json').open('x') as out:json.dump(record,out,indent=2);out.write('\n')
    print(json.dumps(dict(files=len(hashes),fixture_and_hash_seconds=record['fixture_and_hash_seconds'])))


if __name__=='__main__':main()
