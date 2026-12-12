"""Seal source without importing or executing the compiler."""
import ast,datetime,hashlib,json,pathlib,platform

root=pathlib.Path(__file__).resolve().parent
names=['PROTOCOL.md','THEOREM.md','panel.json','solver.py','run_panel.py',
       'run_once.py','freeze.py','check_independent.py']
assert not(root/'run').exists() and not(root/'process.json').exists()
for name in names:
    if name.endswith('.py'):ast.parse((root/name).read_text())
record={'before_compiler_execution':True,'frozen_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'python':platform.python_version(),'cases':6,'process_group_cap_seconds':30,
        'per_case_instrumented_work_limit':200000,
        'sha256':{name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in names}}
with (root/'freeze.json').open('x') as handle:json.dump(record,handle,indent=2,sort_keys=True)
print(json.dumps({'frozen':True,'hashes':len(names),'cases':6}))
