import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();freeze=json.loads((HERE/'freeze.json').read_text())
    assert all(hashlib.sha256((HERE/p).read_bytes()).hexdigest()==h for p,h in freeze['hashes'].items())
    (HERE/'run').mkdir();timed_out=False
    p=subprocess.Popen([sys.executable,'-B',str(HERE/'worker.py')],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    try:stdout,stderr=p.communicate(timeout=max(0,30-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed_out=True
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    write(HERE/'run/process.json',dict(status='PASS' if p.returncode==0 and not timed_out else 'FAIL',returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr))
    return int(p.returncode!=0 or timed_out)
if __name__=='__main__':raise SystemExit(main())
