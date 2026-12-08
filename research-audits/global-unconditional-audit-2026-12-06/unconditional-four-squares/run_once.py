"""Single frozen execution; timeout kills all nested GP/Python leaf workers."""
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
assert not (HERE/'process.json').exists() and not (HERE/'frozen_run').exists()
freeze = json.loads((HERE/'freeze.json').read_text())
for name, digest in freeze['sha256'].items():
    assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
start = perf_counter()
process = subprocess.Popen([sys.executable,'-B',str(HERE/'run_panel.py')],
                           cwd=HERE, text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, start_new_session=True)
timeout = False
try:
    stdout, stderr = process.communicate(timeout=30)
except subprocess.TimeoutExpired:
    timeout = True
    os.killpg(process.pid, signal.SIGKILL)
    stdout, stderr = process.communicate()
elapsed = perf_counter()-start
(HERE/'process.stdout').write_text(stdout)
(HERE/'process.stderr').write_text(stderr)
outcome = {'status':'TIMEOUT' if timeout else ('PASS' if process.returncode == 0 else 'FAIL'),
           'returncode':process.returncode,'wall_seconds':elapsed,'cap_seconds':30,
           'cap_includes':'worker startup, GP startup, all leaf processes and arithmetic',
           'verification_outside_cap':True}
with (HERE/'process.json').open('x') as handle:
    json.dump(outcome,handle,indent=2,sort_keys=True)
    handle.write('\n')
print(json.dumps(outcome,sort_keys=True))
if outcome['status'] == 'PASS':
    result = subprocess.run([sys.executable,'-B',str(HERE/'verify.py')],cwd=HERE)
    sys.exit(result.returncode)
sys.exit(1)
