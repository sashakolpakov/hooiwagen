import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
start=time.perf_counter()
frozen=json.loads((HERE/"freeze.json").read_text())
for name,digest in frozen["sha256"].items():
    assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name
with (HERE/"process_stdout.txt").open("x") as out,(HERE/"process_stderr.txt").open("x") as err:
    p=subprocess.Popen([sys.executable,str(HERE/"run_worker.py")],cwd=HERE,stdout=out,stderr=err,start_new_session=True)
    timeout=False
    try:p.wait(timeout=max(0.001,30-(time.perf_counter()-start)))
    except subprocess.TimeoutExpired:
        timeout=True;os.killpg(p.pid,signal.SIGKILL);p.wait()
record=dict(status="TIMEOUT" if timeout else "PASS" if p.returncode==0 else "FAIL",returncode=p.returncode,aggregate_seconds=time.perf_counter()-start,resource_cap_seconds=30,algebra_verification_only=True)
with (HERE/"process.json").open("x") as f:json.dump(record,f,indent=2);f.write("\n")
print(json.dumps(record));sys.exit(0 if record["status"]=="PASS" else 1)
