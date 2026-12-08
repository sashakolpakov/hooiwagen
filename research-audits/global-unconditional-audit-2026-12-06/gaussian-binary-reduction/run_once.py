"""Verify frozen sources, then enforce the sole 30-second aggregate deadline."""
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter()
    frozen=json.loads((HERE/"freeze.json").read_text())
    for name,digest in frozen["sha256"].items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    with (HERE/"process_stdout.txt").open("x") as out,(HERE/"process_stderr.txt").open("x") as err:
        p=subprocess.Popen([sys.executable,str(HERE/"run_panel.py")],cwd=HERE,stdout=out,stderr=err,start_new_session=True)
        timeout=False
        try:p.wait(timeout=max(0.001,30-(time.perf_counter()-started)))
        except subprocess.TimeoutExpired:
            timeout=True;os.killpg(p.pid,signal.SIGKILL);p.wait()
    elapsed=time.perf_counter()-started
    data=dict(status="TIMEOUT" if timeout else "PASS" if p.returncode==0 else "FAIL",returncode=p.returncode,aggregate_seconds=elapsed,hard_cap_seconds=30,includes_startup_and_independent_checks=True)
    with (HERE/"process.json").open("x") as f:json.dump(data,f,indent=2);f.write("\n")
    print(json.dumps(data));return 0 if data["status"]=="PASS" else 1
if __name__=="__main__":sys.exit(main())
