import json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def descendant_groups(pid):
    """Cover the tiny Popen-to-registry interval before terminating a run."""
    rows=[tuple(map(int,line.split())) for line in subprocess.check_output(['ps','-axo','pid=,ppid=,pgid='],text=True).splitlines() if line.strip()]
    found={pid};changed=True
    while changed:
        new={child for child,parent,group in rows if parent in found};changed=not new.issubset(found);found|=new
    return {group for child,parent,group in rows if child in found}
def main():
    out=HERE/'run';out.mkdir();started=time.perf_counter();timed_out=False
    p=subprocess.Popen([sys.executable,'-B',str(HERE/'run_panel.py'),str(out)],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    try:stdout,stderr=p.communicate(timeout=max(0,480-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed_out=True
        groups=descendant_groups(p.pid)
        try:
            active=json.loads((out/'active_process.json').read_text())
            if active.get('pid'):os.killpg(active['pid'],signal.SIGKILL)
        except (FileNotFoundError,ProcessLookupError,json.JSONDecodeError):pass
        for group in groups:
            try:os.killpg(group,signal.SIGKILL)
            except ProcessLookupError:pass
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    write(out/'process.json',dict(status='PASS' if p.returncode==0 and not timed_out else 'PARTIAL',returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr))
    return int(p.returncode!=0 or timed_out)
if __name__=='__main__':raise SystemExit(main())
