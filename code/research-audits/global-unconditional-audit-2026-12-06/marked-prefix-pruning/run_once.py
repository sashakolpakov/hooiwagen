"""Verify the frozen inputs, then enforce the aggregate 150-second deadline."""
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from time import perf_counter,time

HERE=Path(__file__).resolve().parent
assert not (HERE/'run').exists() and not (HERE/'process.json').exists()
freeze=json.loads((HERE/'freeze.json').read_text())
for name,digest in freeze['sha256'].items():
    assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name
started=perf_counter();deadline=time()+150
p=subprocess.Popen([sys.executable,'-B',str(HERE/'run_panel.py'),str(deadline)],
                   cwd=HERE,start_new_session=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
timeout=False
try:stdout,stderr=p.communicate(timeout=150)
except subprocess.TimeoutExpired:
    timeout=True
    active=HERE/'run/active_group.json'
    if active.exists():
        pid=json.loads(active.read_text()).get('pid')
        if pid:
            try:os.killpg(pid,signal.SIGKILL)
            except ProcessLookupError:pass
    os.killpg(p.pid,signal.SIGKILL)
    stdout,stderr=p.communicate()
(HERE/'process.stdout').write_text(stdout)
(HERE/'process.stderr').write_text(stderr)
record={'status':'TIMEOUT' if timeout else ('PASS' if p.returncode==0 else 'FAIL'),
        'returncode':p.returncode,'wall_seconds':perf_counter()-started,'aggregate_cap_seconds':150}
with (HERE/'process.json').open('x') as handle:
    json.dump(record,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps(record,sort_keys=True))
