import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
records=[]
for name in ("construct","check_independent"):
    with (HERE/(name+"_stdout.txt")).open("x") as out,(HERE/(name+"_stderr.txt")).open("x") as err:
        p=subprocess.run([sys.executable,str(HERE/(name+".py"))],cwd=HERE,stdout=out,stderr=err)
    records.append(dict(stage=name,returncode=p.returncode))
    if p.returncode:break
status="PASS" if len(records)==2 and all(r["returncode"]==0 for r in records) else "FAIL"
with (HERE/"summary.json").open("x") as f:json.dump(dict(status=status,stages=records),f,indent=2);f.write("\n")
sys.exit(0 if status=="PASS" else 1)
