from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from time import perf_counter

here = Path(__file__).resolve().parent
assert not (here/'run_v2').exists() and not (here/'process_v2.json').exists()
freeze = json.loads((here/'freeze_v2.json').read_text())
for name,digest in freeze['sha256'].items():
    assert sha256((here/name).read_bytes()).hexdigest() == digest,name
start = perf_counter()
p = subprocess.Popen([sys.executable,'-B',str(here/'run_v2.py')],cwd=here,
    start_new_session=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
timeout = False
try:
    stdout,stderr = p.communicate(timeout=30)
except subprocess.TimeoutExpired:
    timeout = True
    os.killpg(p.pid,signal.SIGKILL)
    stdout,stderr = p.communicate()
(here/'process_v2.stdout').write_text(stdout)
(here/'process_v2.stderr').write_text(stderr)
result = dict(status='TIMEOUT' if timeout else ('PASS' if p.returncode == 0 else 'FAIL'),
              returncode=p.returncode,wall_seconds=perf_counter()-start,cap_seconds=30,
              includes_all_new_work_and_startup=True,reruns_archived_searches=False)
with (here/'process_v2.json').open('x') as handle:
    json.dump(result,handle,indent=2,sort_keys=True)
    handle.write('\n')
print(json.dumps(result,sort_keys=True))
