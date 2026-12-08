import argparse
import time
import traceback
from pathlib import Path
from producer import Budget,solve
from record_io import read,sha,write


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--run',required=True)
    parser.add_argument('--deadline',required=True,type=float);args=parser.parse_args()
    started=time.perf_counter();here=Path(__file__).resolve().parent;out=Path(args.run)
    panel=read(here/'panel.json');binding=sha(here/'panel.json');rows=[];status='PASS'
    for i,case in enumerate(panel['cases']):
        record=dict(panel_sha256=binding,case_index=i);progress={}
        try:
            result=solve(case,args.deadline,progress)
            record.update(status='PASS',result=result)
        except Budget as error:
            record.update(status='PARTIAL',reason=str(error),progress=progress);status='PARTIAL'
        except Exception as error:
            record.update(status='FAIL',reason=str(error),traceback=traceback.format_exc(),progress=progress);status='FAIL'
        target=out/('case_'+str(i)+'.json');write(target,record)
        rows.append(dict(file=target.name,sha256=sha(target),status=record['status']))
        if record['status']=='PARTIAL':break
    write(out/'results.json',dict(status=status,cases=rows,panel_sha256=binding,
                                  completed_cases=sum(x['status']=='PASS' for x in rows),
                                  producer_seconds=time.perf_counter()-started))
    return 0 if status=='PASS' and len(rows)==len(panel['cases']) else 1


if __name__=='__main__':raise SystemExit(main())
