import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest
from solver import solve
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
def main():
    started=time.monotonic();panel=json.loads((ROOT/'panel.json').read_text());run=ROOT/'run'
    cases=[];failed=False
    for i,data in enumerate(panel['cases']):
        t=time.monotonic();counter=[0]
        def checkpoint(record):
            name=f'checkpoint_{i}_{counter[0]:03d}.json';counter[0]+=1
            write(run/name,dict(input_index=i,panel_sha256=digest(ROOT/'panel.json'),result=record))
        try:
            result=solve(data,checkpoint);record=dict(input_index=i,panel_sha256=digest(ROOT/'panel.json'),result=result,status='completed')
        except BaseException as exc:
            failed=True;traceback.print_exc()
            record=dict(input_index=i,panel_sha256=digest(ROOT/'panel.json'),original_input=data,
                        status='failed',error=repr(exc),checkpoint_count=counter[0])
        record['process_internal_seconds']=time.monotonic()-t
        path=run/f'case_{i}.json';write(path,record)
        cases.append(dict(index=i,path=path.name,sha256=digest(path),status=record['status']))
    write(run/'results.json',dict(status='FAIL' if failed else 'PASS',cases=cases,
        panel_sha256=digest(ROOT/'panel.json'),freeze_sha256=digest(ROOT/'freeze.json'),
        producer_internal_seconds=time.monotonic()-started))
    return int(failed)
if __name__=='__main__':raise SystemExit(main())
