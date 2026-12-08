"""Fixed startup-aware stages; independent checker runs after producer stops."""
import json,os,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,replace,digest,inventory
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(path):
    try:return json.loads(path.read_text()),None
    except BaseException as exc:return None,repr(exc)
def good(p):return p['exit_code']==0 and not p['timed_out'] and p['launch_or_wait_error'] is None
def stage(script,args,cap,label):
    started=time.monotonic();p=None;timed=False;error=None
    out=RUN/(label+'.stdout');err=RUN/(label+'.stderr')
    with out.open('xb') as so,err.open('xb') as se:
        try:
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/script)]+args,cwd=ROOT,stdout=so,stderr=se)
            replace(RUN/'active_process.json',dict(pid=p.pid,script=script,args=args,group=os.getpgrp()))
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
    record=dict(script=script,args=args,cap_seconds=cap,elapsed_seconds=time.monotonic()-started,
                exit_code=None if p is None else p.returncode,timed_out=timed,launch_or_wait_error=error,
                stdout=out.name,stderr=err.name,stdout_sha256=digest(out),stderr_sha256=digest(err))
    write(RUN/(label+'_process.json'),record);return record
def failure(p,record,exists):
    return p['launch_or_wait_error'] is not None or (p['exit_code'] not in (0,None) and not p['timed_out']) or (exists and record is None) or (record is not None and record.get('status')=='failed')
def main():
    started=time.monotonic();panel,_=read(ROOT/'panel.json');stages=[];complete=True;failed=False
    for phase,cap in [('prepare',5),('controls',15),('directions',60),('readout',15)]:
        if not complete:break
        if phase=='readout':
            directions,_=read(RUN/'directions.json');controls,_=read(RUN/'controls.json')
            data=directions['result'];retained=data['dictionary']['retained_count']
            assert data['completed_rows']==list(range(retained)) and data['unstarted_rows']==[]
            assert data['dictionary']['offer_count']==36 and controls['result']['status']=='PASS'
            names=['prepare.json','controls.json','directions.json']
            names += [item['path'] for item in data['rows']]+[item['path'] for item in data['dictionary']['offers']]
            names += [item['path'] for item in controls['result']['records']]
            write(RUN/'readout_authorization.json',dict(panel_sha256=digest(ROOT/'panel.json'),source_sha256=panel['source']['sha256'],
                    all_offers=36,retained_count=retained,inputs={name:digest(RUN/name) for name in names}))
        process=stage('worker.py',[phase],cap,phase);record,error=read(RUN/(phase+'.json'))
        exists=(RUN/(phase+'.json')).exists();complete=good(process) and record is not None and record.get('status')=='completed'
        failed=failed or failure(process,record,exists)
        checkpoints=sorted(RUN.glob('checkpoint_'+phase+'_*.json'));last=None
        if checkpoints:
            value,cp_error=read(checkpoints[-1]);last=dict(path=checkpoints[-1].name,sha256=digest(checkpoints[-1]),read_error=cp_error)
        stages.append(dict(phase=phase,process=process,record_sha256=digest(RUN/(phase+'.json')) if exists else None,
                           read_error=error,last_checkpoint=last,completed=complete))
    result=None;readout,error=read(RUN/'readout.json')
    if readout is not None and readout.get('status')=='completed':result=readout['result']
    else:
        cps=sorted(RUN.glob('checkpoint_readout_*.json'))
        if cps:
            cp,err=read(cps[-1])
            if cp is not None:result=cp['result']
    status='PASS' if complete and len(stages)==4 else ('FAIL' if failed else 'PARTIAL')
    write(RUN/'results.json',dict(status=status,panel_sha256=digest(ROOT/'panel.json'),freeze_sha256=digest(ROOT/'freeze.json'),
          stages=stages,unstarted_stages=[p for p in ('prepare','controls','directions','readout') if p not in [s['phase'] for s in stages]],
          result=result,inherited_costs=panel['inherited_costs'],earlier_source_envelopes=panel['earlier_source_envelopes'],
          producer_envelope_seconds=time.monotonic()-started))
    write(RUN/'initial_inventory.json',inventory(RUN,{'active_process.json','outer.stdout','outer.stderr'}))
    checker=stage('check_independent.py',[],120,'checker');checked,check_error=read(RUN/'independent_results.json')
    passed=status=='PASS' and good(checker) and checked is not None and checked.get('status')=='PASS'
    failed=failed or checker['launch_or_wait_error'] is not None or (checked is not None and checked.get('status')=='FAIL')
    failed=failed or (checker['exit_code'] not in (0,None) and not checker['timed_out'] and checked is None)
    write(RUN/'panel_results.json',dict(status='PASS' if passed else ('FAIL' if failed else 'PARTIAL'),checker_process=checker,
          checker_read_error=check_error,independent_sha256=digest(RUN/'independent_results.json') if (RUN/'independent_results.json').exists() else None,
          panel_seconds=time.monotonic()-started))
    write(RUN/'final_inventory.json',inventory(RUN,{'final_inventory.json','outer_process.json','completion.json','outer.stdout','outer.stderr'}))
    return 0 if passed else 1
if __name__=='__main__':raise SystemExit(main())
