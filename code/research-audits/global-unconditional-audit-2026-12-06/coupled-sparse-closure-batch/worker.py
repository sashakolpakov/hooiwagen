import sys,time,traceback
from pathlib import Path
from record_io import write
from solver import solve
def main():
    started=time.perf_counter();out=Path(sys.argv[1])
    try:
        result=solve(out,started+58);record=dict(process_status='FAIL' if result['status']=='INCONSISTENCY' else 'PASS',result=result)
    except Exception as e:record=dict(process_status='FAIL',error=repr(e),traceback=traceback.format_exc())
    record['seconds']=time.perf_counter()-started;write(out/'result.json',record);return int(record['process_status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
