from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from time import perf_counter

HERE=Path(__file__).resolve().parent
assert not (HERE/'run').exists() and not (HERE/'process.json').exists()
freeze=json.loads((HERE/'freeze.json').read_text())
for name,digest in freeze['sha256'].items():
    assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name
start=perf_counter()
p=subprocess.Popen([sys.executable,'-B',str(HERE/'run_panel.py')],cwd=HERE,
                   start_new_session=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
timeout=False
try:stdout,stderr=p.communicate(timeout=30)
except subprocess.TimeoutExpired:
    timeout=True;os.killpg(p.pid,signal.SIGKILL);stdout,stderr=p.communicate()
(HERE/'process.stdout').write_text(stdout);(HERE/'process.stderr').write_text(stderr)
result={'status':'TIMEOUT' if timeout else ('PASS' if p.returncode==0 else 'FAIL'),
        'returncode':p.returncode,'wall_seconds':perf_counter()-start,'cap_seconds':30,
        'cap_includes_independent_checks_and_process_startups':True}
with (HERE/'process.json').open('x') as handle:
    json.dump(result,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps(result,sort_keys=True))
