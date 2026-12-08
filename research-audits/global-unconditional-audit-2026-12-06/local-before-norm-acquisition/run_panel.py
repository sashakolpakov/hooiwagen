"""Stages inherit this known process group; startup consumes each cap."""
import json,os,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,replace,digest,inventory
ROOT=Path(__file__).resolve().parent
RUN=ROOT/'run'
def stage(script,cap,label):
    started=time.monotonic();p=None;timed=False;error=None
    out=RUN/(label+'.stdout');err=RUN/(label+'.stderr')
    with out.open('xb') as so,err.open('xb') as se:
        try:
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/script)],cwd=ROOT,stdout=so,stderr=se)
            replace(RUN/'active_process.json',dict(pid=p.pid,script=script,group=os.getpgrp()))
            try:p.communicate(timeout=max(.001,cap-(time.monotonic()-started)))
            except subprocess.TimeoutExpired:
                timed=True
                try:p.kill()
                except ProcessLookupError:pass
                p.communicate()
        except BaseException as exc:
            error=repr(exc);traceback.print_exc()
        finally:
            if p is not None and p.poll() is None:
                try:p.kill()
                except ProcessLookupError:pass
                p.wait()
    record=dict(script=script,cap_seconds=cap,elapsed_seconds=time.monotonic()-started,
        exit_code=None if p is None else p.returncode,timed_out=timed,launch_or_wait_error=error,
        stdout=out.name,stderr=err.name,stdout_sha256=digest(out),stderr_sha256=digest(err))
    write(RUN/(label+'_process.json'),record);return record
def main():
    started=time.monotonic();producer=stage('worker.py',15,'producer')
    write(RUN/'initial_inventory.json',inventory(RUN,{'active_process.json','outer.stdout','outer.stderr'}))
    checker=stage('check_independent.py',20,'checker')
    checked=None;read_error=None
    try:checked=json.loads((RUN/'independent_results.json').read_text())
    except BaseException as exc:read_error=repr(exc)
    good=lambda r:r['exit_code']==0 and not r['timed_out'] and r['launch_or_wait_error'] is None
    passed=good(producer) and good(checker) and checked is not None and checked.get('status')=='PASS'
    record=dict(status='PASS' if passed else 'FAIL',producer_process=producer,checker_process=checker,
        independent_sha256=digest(RUN/'independent_results.json') if (RUN/'independent_results.json').exists() else None,
        checker_read_error=read_error,panel_seconds=time.monotonic()-started)
    write(RUN/'panel_results.json',record)
    write(RUN/'final_inventory.json',inventory(RUN,{'final_inventory.json','outer_process.json','completion.json','outer.stdout','outer.stderr'}))
    return 0 if passed else 1
if __name__=='__main__':raise SystemExit(main())
