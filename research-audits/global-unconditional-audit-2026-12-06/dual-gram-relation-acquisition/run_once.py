"""Exclusive, process-group-capped execution. Never overwrites an earlier run."""
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent


def main():
    freeze=json.loads((ROOT/'freeze.json').read_text())
    for name,digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
    run=ROOT/'run';run.mkdir()
    started=time.monotonic()
    process=subprocess.Popen([sys.executable,'-B',str(ROOT/'run_panel.py')],cwd=ROOT,
                             stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
    status='exited'
    try:out,err=process.communicate(timeout=120)
    except subprocess.TimeoutExpired:
        status='timeout';os.killpg(process.pid,signal.SIGKILL);out,err=process.communicate()
    (run/'stdout').write_bytes(out);(run/'stderr').write_bytes(err)
    record=dict(status=status,returncode=process.returncode,cap_seconds=120,
                seconds=time.monotonic()-started,freeze_sha256=hashlib.sha256((ROOT/'freeze.json').read_bytes()).hexdigest())
    with (run/'process.json').open('x') as stream:json.dump(record,stream,indent=2);stream.write('\n')
    print(json.dumps(record))
    return 0 if status=='exited' and process.returncode==0 else 1


if __name__=='__main__':raise SystemExit(main())
