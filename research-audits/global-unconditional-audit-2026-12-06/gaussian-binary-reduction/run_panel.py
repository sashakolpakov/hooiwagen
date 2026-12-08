"""One worker; outputs are exclusive except atomic incumbent checkpoints."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from solver import solve

HERE=Path(__file__).resolve().parent

def dump(path,value):
    with path.open("x") as f:json.dump(value,f,indent=2);f.write("\n")

def main():
    start=time.perf_counter()
    panel=json.loads((HERE/"panel.json").read_text())
    (HERE/"checkpoints").mkdir()
    records=[]
    with (HERE/"results.jsonl").open("x") as out:
        for case in panel["cases"]:
            def checkpoint(value):
                path=HERE/"checkpoints"/(case["id"]+".json");temp=path.with_suffix(".tmp")
                temp.write_text(json.dumps(value)+"\n");os.replace(temp,path)
            public_keys={"id","kind","a","b","c","G","J","work_limit"}
            public_case={k:v for k,v in case.items() if k in public_keys}
            result=solve(public_case,checkpoint=checkpoint)
            result["solver_input"]=public_case
            result["input"]=case
            result["serialized_result_bytes_before_this_field"]=len(json.dumps(result,separators=(",",":"),sort_keys=True).encode())
            out.write(json.dumps(result,separators=(",",":"))+"\n");out.flush();records.append(result)
    dump(HERE/"results.json",records)
    checked=time.perf_counter()
    with (HERE/"independent_stdout.txt").open("x") as stdout,(HERE/"independent_stderr.txt").open("x") as stderr:
        proc=subprocess.run([sys.executable,str(HERE/"check_independent.py")],cwd=HERE,stdout=stdout,stderr=stderr)
    check_elapsed=time.perf_counter()-checked
    statuses=all(r["status"]==c["expected_status"] for r,c in zip(records,panel["cases"]))
    summary=dict(status="PASS" if proc.returncode==0 and statuses else "FAIL",cases=len(records),expected_statuses_match=statuses,independent_returncode=proc.returncode,independent_process_seconds=check_elapsed,solver_seconds=sum(r["elapsed_seconds"] for r in records),worker_seconds=time.perf_counter()-start,panel_sha256=hashlib.sha256((HERE/"panel.json").read_bytes()).hexdigest())
    dump(HERE/"summary.json",summary)
    return 0 if summary["status"]=="PASS" else 1

if __name__=="__main__":sys.exit(main())
