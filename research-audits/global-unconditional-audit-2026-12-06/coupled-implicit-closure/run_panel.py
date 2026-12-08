import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def read(path):
    if not path.exists():return None
    try:return json.loads(path.read_text())
    except Exception as error:return dict(malformed=True,error=repr(error))
def inventory(out):
    return [dict(file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),temporary='.tmp.' in p.name)
            for p in sorted(out.iterdir()) if p.is_file() and p.name not in ('active_process.json',)]
def run(command,seconds,out,label):
    started=time.perf_counter();p=subprocess.Popen(command,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    write(out/'active_process.json',dict(pid=p.pid,label=label),exclusive=False);timed_out=False
    try:stdout,stderr=p.communicate(timeout=max(0,seconds-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed_out=True
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    finally:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        write(out/'active_process.json',dict(pid=None,label=None),exclusive=False)
    record=dict(command=command,returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr)
    write(out/(label+'_process.json'),record);return record
def main():
    started=time.perf_counter();out=Path(sys.argv[1]);worker=run([sys.executable,'-B',str(HERE/'worker.py'),str(out)],120,out,'worker')
    write(out/'results.json',dict(worker=worker,record=read(out/'result.json'),checkpoint=read(out/'backend_checkpoint.json'),
          artifact_inventory=inventory(out),seconds_before_checker=time.perf_counter()-started))
    checker=run([sys.executable,'-B',str(HERE/'check_independent.py'),str(out)],120,out,'checker')
    verification=read(out/'independent_results.json');record=read(out/'result.json')
    ok=worker['returncode']==0 and record and record.get('process_status')=='PASS' and checker['returncode']==0 and verification and verification.get('status')=='PASS'
    write(out/'completion.json',dict(status='PASS' if ok else 'PARTIAL',seconds=time.perf_counter()-started,
                                     checker=checker,final_inventory=inventory(out)))
    return int(not ok)
if __name__=='__main__':raise SystemExit(main())
