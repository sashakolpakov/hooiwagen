"""One producer and independent checker in the known outer process group."""
import json,os,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,replace,digest,inventory
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(path):
    try:return json.loads(path.read_text()),None
    except BaseException as exc:return None,repr(exc)
def good(p):return p['exit_code']==0 and not p['timed_out'] and p['launch_or_wait_error'] is None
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
        except BaseException as exc:error=repr(exc);traceback.print_exc()
        finally:
            if p is not None and p.poll() is None:
                try:p.kill()
                except ProcessLookupError:pass
                p.wait()
    rec=dict(script=script,cap_seconds=cap,elapsed_seconds=time.monotonic()-started,
             exit_code=None if p is None else p.returncode,timed_out=timed,launch_or_wait_error=error,
             stdout=out.name,stderr=err.name,stdout_sha256=digest(out),stderr_sha256=digest(err))
    write(RUN/(label+'_process.json'),rec);return rec

def main():
    started=time.monotonic();panel,_=read(ROOT/'panel.json')
    producer=stage('worker.py',30,'producer');record,error=read(RUN/'producer.json')
    cps=sorted(RUN.glob('checkpoint_*.json'));result=None;checkpoint=None
    if record is not None and record.get('status')=='completed':result=record['result']
    elif cps:
        cp,cp_error=read(cps[-1])
        if cp is not None:result=cp['result'];checkpoint=dict(path=cps[-1].name,sha256=digest(cps[-1]))
    complete=good(producer) and record is not None and record.get('status')=='completed'
    failure=producer['launch_or_wait_error'] is not None or (producer['exit_code'] not in (0,None) and not producer['timed_out'])
    failure=failure or ((RUN/'producer.json').exists() and record is None)
    failure=failure or (record is not None and record.get('status')=='failed')
    status='PASS' if complete else ('FAIL' if failure else 'PARTIAL')
    write(RUN/'results.json',dict(status=status,panel_sha256=digest(ROOT/'panel.json'),freeze_sha256=digest(ROOT/'freeze.json'),
         producer_process=producer,producer_sha256=digest(RUN/'producer.json') if (RUN/'producer.json').exists() else None,
         producer_read_error=error,last_checkpoint=checkpoint,result=result,inherited_costs=panel['inherited_costs'],
         producer_envelope_seconds=time.monotonic()-started))
    write(RUN/'initial_inventory.json',inventory(RUN,{'active_process.json','outer.stdout','outer.stderr'}))
    checker=stage('check_independent.py',60,'checker');checked,error=read(RUN/'independent_results.json')
    passed=complete and good(checker) and checked is not None and checked.get('status')=='PASS'
    failed=failure or checker['launch_or_wait_error'] is not None or (checked is not None and checked.get('status')=='FAIL')
    failed=failed or (checker['exit_code'] not in (0,None) and not checker['timed_out'] and checked is None)
    write(RUN/'panel_results.json',dict(status='PASS' if passed else ('FAIL' if failed else 'PARTIAL'),
          checker_process=checker,checker_read_error=error,independent_sha256=digest(RUN/'independent_results.json') if (RUN/'independent_results.json').exists() else None,
          panel_seconds=time.monotonic()-started))
    write(RUN/'final_inventory.json',inventory(RUN,{'final_inventory.json','outer_process.json','completion.json','outer.stdout','outer.stderr'}))
    return 0 if passed else 1
if __name__=='__main__':raise SystemExit(main())
