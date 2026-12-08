import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
names=['PROTOCOL.md','build.py','check_independent.py','worker.py','run_once.py']
assert not any((ROOT/x).exists() for x in ['freeze.json','results.json','independent_results.json','process.json'])
hashes={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names}
with (ROOT/'freeze.json').open('x') as f: json.dump({'sources':hashes,'cap_seconds':30},f,indent=2)
start=time.perf_counter()
with (ROOT/'stdout.txt').open('x') as out,(ROOT/'stderr.txt').open('x') as err:
    p=subprocess.Popen([sys.executable,str(ROOT/'worker.py')],cwd=ROOT,stdout=out,stderr=err,start_new_session=True)
    try:
        p.wait(timeout=max(0,30-(time.perf_counter()-start))); status='PASS' if p.returncode==0 else 'FAIL'
    except subprocess.TimeoutExpired:
        os.killpg(p.pid,signal.SIGKILL); p.wait(); status='TIMEOUT'
record={'status':status,'returncode':p.returncode,'seconds':time.perf_counter()-start,
        'cap_seconds':30,'hashes_unchanged':all(hashlib.sha256((ROOT/n).read_bytes()).hexdigest()==h for n,h in hashes.items())}
if not record['hashes_unchanged']: record['status']='HASH_FAILURE'
with (ROOT/'process.json').open('x') as f: json.dump(record,f,indent=2)
print(json.dumps(record))
sys.exit(0 if record['status']=='PASS' else 1)
