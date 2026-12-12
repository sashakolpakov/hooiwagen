"""Seal the reviewed sources and fixed matrices; no optimizer execution."""
import ast
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
names=['PROTOCOL.md','build_panel.py','fresh32_fixture.gp','panel.json','provenance.json',
       'prepare.gp','search.gp','backend.py','worker.py','run_panel.py','run_once.py',
       'check_artifacts.py','independent_tiny.py','freeze.py']
for name in names:
    if name.endswith('.py'):ast.parse((HERE/name).read_text(),filename=name)
originals=json.loads((HERE/'provenance.json').read_text())
for path,digest in originals.items():
    name='../../../'+path
    assert sha256((HERE/name).read_bytes()).hexdigest()==digest
    names.append(name)
result={'frozen_utc':datetime.now(timezone.utc).isoformat(),
        'before_any_optimizer_execution':True,'fixtures':9,'modes':4,
        'sha256':{name:sha256((HERE/name).read_bytes()).hexdigest() for name in names}}
with (HERE/'freeze.json').open('x') as handle:
    json.dump(result,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps({'frozen':True,'hashed_sources':len(names)}))
