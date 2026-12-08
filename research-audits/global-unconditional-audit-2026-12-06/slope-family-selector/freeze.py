"""Construct input fixtures and seal all sources before any selector call."""
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
FILES=['PROTOCOL.md','build_panel.py','solver.py','run_worker.py','run_once.py',
       'freeze.py','check_independent.py','panel.json','provenance.json']


def main():
    assert not (ROOT/'freeze.json').exists()
    assert not (ROOT/'results.json').exists()
    assert (ROOT/'check_independent.py').exists()
    start=time.monotonic()
    subprocess.run([sys.executable,'-B',str(ROOT/'build_panel.py')],cwd=ROOT,check=True)
    hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in FILES}
    record=dict(created_utc=datetime.now(timezone.utc).isoformat(),
                fixture_and_hash_seconds=time.monotonic()-start,sha256=hashes)
    with (ROOT/'freeze.json').open('x') as out:
        json.dump(record,out,indent=2); out.write('\n')
    print(json.dumps({'sealed_files':len(FILES),'seconds':time.monotonic()-start}),flush=True)


if __name__=='__main__':
    main()
