"""Single exclusive 35-second wrapper. No automatic retry."""
import json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write,digest_file
def kill(pid):
    if pid:
        try: os.killpg(pid,signal.SIGKILL)
        except ProcessLookupError: pass
def main():
    started=time.perf_counter(); root=Path(__file__).resolve().parent
    freeze=json.loads((root/'freeze.json').read_text())
    for name,h in freeze['files'].items(): assert digest_file(root/name)==h,name
    run=root/'run'; run.mkdir(exist_ok=False); p=None; timed=False; failure=None
    with (run/'outer.stdout').open('xb') as out,(run/'outer.stderr').open('xb') as err:
        try:
            p=subprocess.Popen([sys.executable,'-B',str(root/'run_panel.py')],cwd=root,stdout=out,stderr=err,start_new_session=True)
            try: p.wait(timeout=max(.001,35-(time.perf_counter()-started)))
            except subprocess.TimeoutExpired:
                timed=True; kill(p.pid); p.wait()
        except Exception as error:
            failure=repr(error); err.write((failure+'\n').encode())
        finally:
            # Both workers inherit this group; cleanup never depends on the
            # mutable registration file or a detached-child PID snapshot.
            if p is not None: kill(p.pid)
            if p is not None and p.poll() is None: kill(p.pid); p.wait()
    code=p.returncode if p is not None else None
    write(run/'outer_process.json',{'cap_seconds':35,'seconds':time.perf_counter()-started,'timed_out':timed,'exit_code':code,'launch_or_wait_error':failure,'freeze_sha256':digest_file(root/'freeze.json')})
    return code if code is not None and failure is None and not timed else 2
if __name__=='__main__': sys.exit(main())
