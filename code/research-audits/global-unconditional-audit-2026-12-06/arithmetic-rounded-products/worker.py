import hashlib,json,sys,traceback,time
from pathlib import Path
from record_io import write
from processor import solve
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
def main():
    index=int(sys.argv[1]);out=Path(sys.argv[2]);source=HERE/'panel.json';panel=json.loads(source.read_text())
    data=panel['cases'][index];started=time.perf_counter()
    def checkpoint(result):write(out/f'checkpoint_{index}.json',dict(id=data['id'],input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),result=result),exclusive=False)
    try:result=solve(data,index,checkpoint);status='PASS'
    except Exception as e:result=dict(status='ERROR',error=repr(e),traceback=traceback.format_exc());status='FAIL'
    write(out/f'case_{index}.json',dict(id=data['id'],input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),process_status=status,result=result,worker_seconds=time.perf_counter()-started))
    return int(status!='PASS')
if __name__=='__main__':raise SystemExit(main())
