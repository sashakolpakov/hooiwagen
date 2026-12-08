"""Bounded fresh stages in one process group; startup consumes each cap."""
import json,os,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,replace,digest,inventory
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'

def stage(arguments,cap,label):
    started=time.monotonic();p=None;timed=False;error=None
    out=RUN/(label+'.stdout');err=RUN/(label+'.stderr')
    with out.open('xb') as so,err.open('xb') as se:
        try:
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/arguments[0])]+arguments[1:],cwd=ROOT,stdout=so,stderr=se)
            replace(RUN/'active_process.json',dict(pid=p.pid,arguments=arguments,group=os.getpgrp()))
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
    record=dict(arguments=arguments,cap_seconds=cap,elapsed_seconds=time.monotonic()-started,
                exit_code=None if p is None else p.returncode,timed_out=timed,launch_or_wait_error=error,
                stdout=out.name,stderr=err.name,stdout_sha256=digest(out),stderr_sha256=digest(err))
    write(RUN/(label+'_process.json'),record);return record

def read(path):
    try:return json.loads(path.read_text()),None
    except BaseException as exc:return None,repr(exc)

def main():
    started=time.monotonic();cases=[];processes=[];panel=json.loads((ROOT/'panel.json').read_text())
    for i in range(2):
        process=stage(['worker.py',str(i)],30,f'case_{i}');processes.append(process);path=RUN/f'case_{i}.json'
        record,error=read(path)
        if record is None and not path.exists():
            checkpoints=sorted(RUN.glob(f'checkpoint_{i}_*.json'))
            record=dict(status='partial' if process['timed_out'] else 'failed',input_index=i,
                        original_input=panel['cases'][i],panel_sha256=digest(ROOT/'panel.json'),read_error=error,
                        last_checkpoint=checkpoints[-1].name if checkpoints else None,
                        last_checkpoint_sha256=digest(checkpoints[-1]) if checkpoints else None)
            write(path,record)
        cases.append(dict(index=i,path=path.name,sha256=digest(path) if path.exists() else None,
                          status=record.get('status') if record else 'malformed',read_error=error,
                          process_path=f'case_{i}_process.json',process_sha256=digest(RUN/f'case_{i}_process.json')))
    controls=stage(['worker.py','controls'],5,'controls');processes.append(controls)
    record,error=read(RUN/'controls.json')
    good=lambda p:p['exit_code']==0 and not p['timed_out'] and p['launch_or_wait_error'] is None
    complete=all(good(p) for p in processes) and all(c['status']=='completed' for c in cases) and record is not None and record.get('status')=='completed'
    failed=any(p['launch_or_wait_error'] is not None or (p['exit_code'] not in (0,None) and not p['timed_out']) for p in processes)
    failed=failed or any(c['status'] in ('failed','malformed') for c in cases) or (record is not None and record.get('status')=='failed')
    producer_status='PASS' if complete else ('FAIL' if failed else 'PARTIAL')
    write(RUN/'results.json',dict(status=producer_status,cases=cases,
        controls_path='controls.json',controls_sha256=digest(RUN/'controls.json') if (RUN/'controls.json').exists() else None,
        controls_read_error=error,processes=processes,panel_sha256=digest(ROOT/'panel.json'),
        freeze_sha256=digest(ROOT/'freeze.json'),producer_envelope_seconds=time.monotonic()-started))
    write(RUN/'initial_inventory.json',inventory(RUN,{'active_process.json','outer.stdout','outer.stderr'}))
    checker=stage(['check_independent.py'],90,'checker');checked,error=read(RUN/'independent_results.json')
    passed=complete and good(checker) and checked is not None and checked.get('status')=='PASS'
    rejected=failed or checker['launch_or_wait_error'] is not None or (checked is not None and checked.get('status')=='FAIL')
    rejected=rejected or (checker['exit_code'] not in (0,None) and not checker['timed_out'] and checked is None)
    report=dict(status='PASS' if passed else ('FAIL' if rejected else 'PARTIAL'),checker_process=checker,
                independent_sha256=digest(RUN/'independent_results.json') if (RUN/'independent_results.json').exists() else None,
                checker_read_error=error,panel_seconds=time.monotonic()-started)
    write(RUN/'panel_results.json',report)
    write(RUN/'final_inventory.json',inventory(RUN,{'final_inventory.json','outer_process.json','completion.json','outer.stdout','outer.stderr'}))
    return 0 if passed else 1
if __name__=='__main__':raise SystemExit(main())
