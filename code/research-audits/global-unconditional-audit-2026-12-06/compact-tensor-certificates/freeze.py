import ast
from datetime import datetime,timezone
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
names=['PROTOCOL.md','verifier.py','build_panel.py','panel.json','amplification.json',
       'check_kernels.py','check_amplification.py','run_panel.py','run_once.py','freeze.py']
for name in names:
    if name.endswith('.py'):ast.parse((HERE/name).read_text(),filename=name)
panel=json.loads((HERE/'panel.json').read_text())
assert len(panel)==25
record={'frozen_utc':datetime.now(timezone.utc).isoformat(),'cases':len(panel),
        'before_kernel_execution':True,'process_group_cap_seconds':30,
        'default_instrumented_work_limit':2000000,'default_stored_integer_bit_limit':200000,
        'python':sys.version,'python_flint':version('python-flint'),
        'sha256':{name:sha256((HERE/name).read_bytes()).hexdigest() for name in names}}
with (HERE/'freeze.json').open('x') as handle:
    json.dump(record,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps({'frozen':True,'cases':len(panel),'hashes':len(names)}))
