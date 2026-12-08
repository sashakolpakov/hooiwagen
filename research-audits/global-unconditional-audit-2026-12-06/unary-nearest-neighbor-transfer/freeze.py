"""Exclusive ten-second constructor/seal envelope. Never retry a failed seal."""
import json,os,signal,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,digest
ROOT=Path(__file__).resolve().parent

def kill_group(p):
    if p is not None:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass

def main():
    started=time.monotonic();assert not any((ROOT/name).exists() for name in ('seal_start.json','panel.json','freeze.json','run'))
    write(ROOT/'seal_start.json',dict(status='STARTED',cap_seconds=10))
    p=None;timed=False;error=None;code=None
    stdout=ROOT/'seal_stdout.log';stderr=ROOT/'seal_stderr.log'
    with stdout.open('xb') as out,stderr.open('xb') as err:
        try:
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/'_seal_worker.py')],cwd=ROOT,stdout=out,stderr=err,start_new_session=True)
            remaining=10-(time.monotonic()-started)
            if remaining<=0:raise subprocess.TimeoutExpired(p.args,0)
            p.communicate(timeout=remaining);code=p.returncode
        except subprocess.TimeoutExpired:timed=True
        except Exception:error=traceback.format_exc()
        finally:
            kill_group(p)
            if p is not None:p.wait();code=p.returncode
    elapsed=time.monotonic()-started
    if elapsed>10:timed=True
    valid=not timed and error is None and code==0 and (ROOT/'freeze.json').is_file()
    record=dict(status='PASS' if valid else 'FAIL',cap_seconds=10,seconds=elapsed,exit_code=code,timed_out=timed,
                launch_or_wait_error=error,stdout=stdout.name,stderr=stderr.name,stdout_sha256=digest(stdout),stderr_sha256=digest(stderr),
                freeze_sha256=digest(ROOT/'freeze.json') if (ROOT/'freeze.json').is_file() else None)
    write(ROOT/'seal_process.json',record);print(json.dumps(record));return 0 if valid else 2
if __name__=='__main__':raise SystemExit(main())
