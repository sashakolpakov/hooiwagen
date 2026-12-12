import hashlib,json,sys,time,traceback
from pathlib import Path
from record_io import write
from solver import solve
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();out=Path(sys.argv[1]);path=HERE/'input.json';data=json.loads(path.read_text());digest=hashlib.sha256(path.read_bytes()).hexdigest()
    def checkpoint(result):write(out/'checkpoint.json',dict(input_sha256=digest,result=result),exclusive=False)
    try:result=solve(data,checkpoint);status='PASS'
    except Exception as error:result=dict(status='ERROR',error=repr(error),traceback=traceback.format_exc());status='FAIL'
    write(out/'result.json',dict(input_sha256=digest,process_status=status,result=result,worker_seconds=time.perf_counter()-started));return int(status!='PASS')
if __name__=='__main__':raise SystemExit(main())
