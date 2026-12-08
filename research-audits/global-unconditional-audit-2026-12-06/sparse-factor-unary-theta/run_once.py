"""One immutable run; aggregate deadline includes fixture construction/sealing."""
import json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import publish
HERE=Path(__file__).resolve().parent
def groups(pid):
    entries=[tuple(map(int,line.split())) for line in subprocess.check_output(['ps','-axo','pid=,ppid=,pgid='],text=True).splitlines() if line.strip()]
    found={pid}
    while True:
        more={child for child,parent,group in entries if parent in found}
        if more<=found:break
        found|=more
    return {group for child,parent,group in entries if child in found}
def main():
    start=time.perf_counter();out=HERE/'run';assert not out.exists() and not (HERE/'freeze.json').exists();out.mkdir()
    try:frozen=subprocess.run([sys.executable,'-B',str(HERE/'freeze.py')],cwd=HERE,capture_output=True,text=True,timeout=max(0,220-(time.perf_counter()-start)))
    except subprocess.TimeoutExpired as error:
        publish(out/'process.json',dict(status='PARTIAL',stage='freeze',timed_out=True,seconds=time.perf_counter()-start,error=repr(error)));return 1
    publish(out/'freeze_process.json',dict(returncode=frozen.returncode,seconds=time.perf_counter()-start,stdout=frozen.stdout,stderr=frozen.stderr))
    if frozen.returncode:
        publish(out/'process.json',dict(status='FAIL',stage='freeze',seconds=time.perf_counter()-start));return 1
    p=subprocess.Popen([sys.executable,'-B',str(HERE/'run_panel.py'),str(out)],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True);timeout=False
    try:stdout,stderr=p.communicate(timeout=max(0,220-(time.perf_counter()-start)))
    except subprocess.TimeoutExpired:
        timeout=True;allgroups=groups(p.pid)
        try:
            active=json.loads((out/'active_process.json').read_text())
            if active.get('pid'):allgroups.add(active['pid'])
        except (FileNotFoundError,json.JSONDecodeError):pass
        for group in allgroups|{p.pid}:
            try:os.killpg(group,signal.SIGKILL)
            except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    publish(out/'process.json',dict(status='PASS' if p.returncode==0 and not timeout else 'PARTIAL',returncode=p.returncode,timed_out=timeout,seconds=time.perf_counter()-start,cap_seconds=220,stdout=stdout,stderr=stderr))
    return int(p.returncode!=0 or timeout)
if __name__=='__main__':raise SystemExit(main())
