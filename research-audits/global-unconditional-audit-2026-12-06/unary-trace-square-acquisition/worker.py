"""One case or four controls per fresh process; immutable checkpoints."""
import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent

def main():
    started=time.monotonic();mode=sys.argv[1];run=ROOT/'run';panel=json.loads((ROOT/'panel.json').read_text())
    if mode=='controls':
        from controls import run as execute
        path=run/'controls.json'
        try:record=dict(status='completed',result=execute())
        except BaseException as exc:
            traceback.print_exc();record=dict(status='failed',error=repr(exc))
    else:
        from solver import solve
        index=int(mode);data=panel['cases'][index];counter=[0];path=run/f'case_{index}.json'
        def checkpoint(result):
            k=counter[0];counter[0]+=1
            write(run/f'checkpoint_{index}_{k:04d}.json',dict(input_index=index,panel_sha256=digest(ROOT/'panel.json'),result=result))
        try:record=dict(status='completed',input_index=index,result=solve(data,checkpoint),checkpoint_count=counter[0])
        except BaseException as exc:
            traceback.print_exc();record=dict(status='failed',input_index=index,original_input=data,error=repr(exc),checkpoint_count=counter[0])
    record.update(panel_sha256=digest(ROOT/'panel.json'),internal_seconds=time.monotonic()-started)
    write(path,record);return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
