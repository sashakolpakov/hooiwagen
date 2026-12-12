import hashlib,json,sys,traceback,time
from pathlib import Path
from record_io import write
from solver import solve
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
def main():
    index=int(sys.argv[1]);out=Path(sys.argv[2]);source=HERE/'panel.json';panel=json.loads(source.read_text());data=panel['cases'][index];started=time.perf_counter();childout=out/f'children_{index}';childout.mkdir()
    def checkpoint(result):write(out/f'checkpoint_{index}.json',dict(id=data['id'],input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),result=result),exclusive=False)
    try:
        result=solve(data,childout,checkpoint)
        status='FAIL' if any(c.get('recognition',{}).get('process',{}).get('returncode',0)!=0 and not c['recognition']['process']['timed_out'] for c in result['children']) else 'PASS'
    except Exception as error:result=dict(status='ERROR',error=repr(error),traceback=traceback.format_exc());status='FAIL'
    write(out/f'case_{index}.json',dict(id=data['id'],input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),process_status=status,result=result,worker_seconds=time.perf_counter()-started))
    return int(status!='PASS')
if __name__=='__main__':raise SystemExit(main())
