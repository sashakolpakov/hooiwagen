"""Copy certified arithmetic inputs and seal all source dependencies once."""
import hashlib,json,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
LOCAL=['PROTOCOL.md','dependencies.py','mixed_bank.py','closure.py','ransac.py','acquisition.py',
       'build_panel.py','case_worker.py','record_io.py','run_panel.py','run_once.py','freeze.py',
       'check_independent.py','panel.json','provenance.json']
PREVIOUS=['dependencies.py','gaussian.py','relative_bank.py','normalized_solver.py','check_independent.py',
          'freeze.json','run/results.json','run/independent_results.json']
OLD=['arithmetic.py','solver.py','family_selector.py','check_independent_v2.py']
FILES=LOCAL+['../normalized-norm-relation-acquisition/'+p for p in PREVIOUS]+[
    '../dual-gram-relation-acquisition/'+p for p in OLD]+[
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
