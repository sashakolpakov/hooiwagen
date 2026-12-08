"""One fixed 30-second process group; no retries or previous imports."""
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
from record_io import manifests,read,sha,write


def process(argv,deadline,out,label):
    started=time.perf_counter();proc=None;status='FAIL';code=None
    with (out/(label+'.stdout')).open('xb') as stdout,(out/(label+'.stderr')).open('xb') as stderr:
        try:
            if started>=deadline:raise TimeoutError('aggregate budget before startup')
            proc=subprocess.Popen(argv,cwd=Path(__file__).resolve().parent,stdout=stdout,stderr=stderr,
                                  start_new_session=True)
            remaining=deadline-time.perf_counter()
            if remaining<=0:raise subprocess.TimeoutExpired(argv,0)
            code=proc.wait(timeout=remaining);status='PASS' if code==0 else 'FAIL'
        except (TimeoutError,subprocess.TimeoutExpired):
            status='TIMEOUT'
            if proc:
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                code=proc.wait()
    return dict(status=status,returncode=code,seconds=time.perf_counter()-started)


def main():
    started=time.perf_counter();deadline=started+30;here=Path(__file__).resolve().parent
    out=here/'run';out.mkdir(exist_ok=False);frozen=manifests(here)
    processes={}
    processes['producer']=process([sys.executable,'-B','worker.py','--run',str(out),
                                   '--deadline',str(deadline-1)],deadline,out,'producer')
    processes['checker']=process([sys.executable,'-B','check_independent.py',str(out)],
                                  deadline,out,'checker')
    status='PASS' if all(p['status']=='PASS' for p in processes.values()) else 'PARTIAL'
    bindings={}
    for name in ('results.json','independent_results.json'):
        target=out/name
        if target.exists():
            bindings[name]=sha(target)
            try:
                if read(target).get('status')!='PASS':status='PARTIAL'
            except (ValueError,KeyError):status='PARTIAL'
        else:status='PARTIAL'
    inventory=[dict(file=str(p.relative_to(out)),bytes=p.stat().st_size,sha256=sha(p))
               for p in sorted(out.iterdir()) if p.is_file()]
    write(out/'completion.json',dict(status=status,processes=processes,bindings=bindings,
                                     freeze_sha256=sha(here/'freeze.json'),inventory=inventory,
                                     whole_process_seconds=time.perf_counter()-started,
                                     seal_seconds=frozen['seal_seconds']))
    return 0 if status=='PASS' else 1


if __name__=='__main__':raise SystemExit(main())
