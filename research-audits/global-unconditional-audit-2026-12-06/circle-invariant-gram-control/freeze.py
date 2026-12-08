import ast
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
NAMES=["PROTOCOL.md","construct.py","check_independent.py","run_worker.py","run_once.py","freeze.py"]
for name in NAMES:
    if name.endswith(".py"):ast.parse((HERE/name).read_text())
assert not (HERE/"results.json").exists()
with (HERE/"freeze.json").open("x") as f:
    json.dump(dict(protocol="circle-invariant-gram-control-v1",sha256={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in NAMES}),f,indent=2);f.write("\n")
