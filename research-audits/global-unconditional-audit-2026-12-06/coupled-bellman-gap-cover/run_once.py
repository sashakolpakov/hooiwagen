import os,signal,subprocess,sys,time
from pathlib import Path
from scan import publish
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'run';out.mkdir();started=time.perf_counter();timed_out=False
    p=subprocess.Popen([sys.executable,'-B',str(HERE/'scan.py')],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    try:stdout,stderr=p.communicate(timeout=max(0,20-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed_out=True
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    finally:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
    publish(out/'process.json',dict(status='PASS' if p.returncode==0 and not timed_out else 'FAIL',returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr))
    return int(p.returncode!=0 or timed_out)
if __name__=='__main__':raise SystemExit(main())
