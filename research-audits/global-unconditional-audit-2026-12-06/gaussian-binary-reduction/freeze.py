import ast
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
FILES=["PROTOCOL.md","THEOREM.md","solver.py","build_panel.py","panel.json","run_panel.py","run_once.py","freeze.py","check_independent.py"]
if __name__=="__main__":
    for name in FILES:
        if name.endswith(".py"):ast.parse((HERE/name).read_text())
    assert not (HERE/"results.jsonl").exists()
    with (HERE/"freeze.json").open("x") as f:
        json.dump(dict(protocol="gaussian-binary-reduction-v1",sha256={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in FILES}),f,indent=2);f.write("\n")
