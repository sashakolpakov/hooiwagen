"""Exclusive checkpoints and original-input binding for one bounded attempt."""
import hashlib,json
from pathlib import Path
import sys,time,traceback
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;started=time.monotonic()
from acquisition import solve
from record_io import write_json_exclusive
import_seconds=time.monotonic()-started

def main():
    index=int(sys.argv[1]);output=Path(sys.argv[2]);phases=[]
    freeze=json.loads((ROOT/'freeze.json').read_text())
    for name,digest in freeze['sha256'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
    panel=json.loads((ROOT/'panel.json').read_text());case=panel['cases'][index]
    def checkpoint(phase,value):
        target=ROOT/'run'/f'case_{index}.{len(phases):03d}_{phase}.json'
        write_json_exclusive(target,value)
        phases.append(dict(phase=phase,file=target.name,sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
                           worker_seconds=time.monotonic()-started))
    try:
        result=solve(case,index,checkpoint)
        record=dict(status='completed',input_sha256=hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest(),
            result=result,phases=phases,import_seconds=import_seconds,worker_seconds=time.monotonic()-started);code=0
    except Exception as exc:
        record=dict(status='failed',id=case['id'],error=repr(exc),traceback=traceback.format_exc(),
                    phases=phases,import_seconds=import_seconds,worker_seconds=time.monotonic()-started);code=1
    write_json_exclusive(output,record);return code

if __name__=='__main__':raise SystemExit(main())
