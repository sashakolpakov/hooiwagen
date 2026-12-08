"""Exclusive single 105-second process-group envelope."""
import json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent

def descendant_groups(pid):
    rows=[tuple(map(int,line.split())) for line in subprocess.check_output(['ps','-axo','pid=,ppid=,pgid='],text=True).splitlines() if line.strip()]
    found={pid};changed=True
    while changed:
        new={child for child,parent,group in rows if parent in found};changed=not new.issubset(found);found|=new
    return {group for child,parent,group in rows if child in found}

def stop_recorded(out):
    try:
        active=json.loads((out/'active_process.json').read_text())
        if active.get('pid'):os.killpg(active['pid'],signal.SIGKILL)
    except (OSError,ValueError):pass

def main():
    out=HERE/'run';out.mkdir();started=time.perf_counter();timed=False
    assert (HERE/'freeze.json').exists()
    p=subprocess.Popen([sys.executable,'-B',str(HERE/'run_panel.py'),str(out)],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    try:
        try:stdout,stderr=p.communicate(timeout=max(.001,105-(time.perf_counter()-started)))
        except subprocess.TimeoutExpired:
            timed=True
            try:groups=descendant_groups(p.pid)
            except (OSError,ValueError,subprocess.SubprocessError):groups=set()
            stop_recorded(out)
            for group in groups|{p.pid}:
                try:os.killpg(group,signal.SIGKILL)
                except ProcessLookupError:pass
            stdout,stderr=p.communicate()
    finally:
        stop_recorded(out)
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
    write(out/'process.json',dict(status='PASS' if p.returncode==0 and not timed else 'PARTIAL',
        returncode=p.returncode,timed_out=timed,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr))
    return int(p.returncode!=0 or timed)
if __name__=='__main__':raise SystemExit(main())
