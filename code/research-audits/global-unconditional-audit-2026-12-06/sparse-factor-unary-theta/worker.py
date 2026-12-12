import hashlib,json,sys,time
from pathlib import Path
from record_io import publish
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();out=Path(sys.argv[1]);index=int(sys.argv[2]);panelpath=HERE/'panel.json'
    panel=json.loads(panelpath.read_text());data=panel['cases'][index];seq=0
    from solver import solve
    imported=time.perf_counter()-started
    def checkpoint(result):
        nonlocal seq
        publish(out/f'checkpoint_{index}_{seq:05}.json',dict(index=index,panel_sha256=hashlib.sha256(panelpath.read_bytes()).hexdigest(),result=result));seq+=1
    result=solve(data,checkpoint)
    publish(out/f'case_{index}.json',dict(status='completed',index=index,id=data['id'],panel_sha256=hashlib.sha256(panelpath.read_bytes()).hexdigest(),
        result=result,import_seconds=imported,worker_seconds=time.perf_counter()-started,checkpoint_count=seq))
if __name__=='__main__':main()
