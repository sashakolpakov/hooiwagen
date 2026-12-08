"""Exclusive 30-second aggregate process-group cap, including the verifier."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent


def main():
    assert not (ROOT/'process.json').exists()
    assert not (ROOT/'results.json').exists()
    start=time.monotonic()
    with (ROOT/'process.stdout').open('x') as out, (ROOT/'process.stderr').open('x') as err:
        process=subprocess.Popen([sys.executable,'-B',str(ROOT/'run_worker.py')],
                                 cwd=ROOT,stdout=out,stderr=err,start_new_session=True)
        try:
            code=process.wait(timeout=30)
            status='PASS' if code==0 else 'FAIL'
        except subprocess.TimeoutExpired:
            os.killpg(process.pid,signal.SIGKILL)
            code=process.wait(); status='TIMEOUT'
    record=dict(status=status,returncode=code,elapsed_seconds=time.monotonic()-start,
                hard_cap_seconds=30,includes_startup_and_independent_check=True,
                excludes_fixture_construction_and_freezing=True)
    with (ROOT/'process.json').open('x') as target:
        json.dump(record,target,indent=2); target.write('\n')
    print(json.dumps(record),flush=True)
    return 0 if status=='PASS' else 1


if __name__=='__main__':
    raise SystemExit(main())
