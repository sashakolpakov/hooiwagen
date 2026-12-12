"""Complete both power phases before dependent readout; one process group."""
import json,os,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,replace,digest,inventory
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(path):
    try:return json.loads(path.read_text()),None
    except BaseException as exc:return None,repr(exc)
def good(p):return p['exit_code']==0 and not p['timed_out'] and p['launch_or_wait_error'] is None
def failed(p):return p['launch_or_wait_error'] is not None or (p['exit_code'] not in (0,None) and not p['timed_out'])
def stage(args,cap,label):
    started=time.monotonic();p=None;timed=False;error=None
    out=RUN/(label+'.stdout');err=RUN/(label+'.stderr')
    with out.open('xb') as so,err.open('xb') as se:
        try:
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/args[0])]+args[1:],cwd=ROOT,stdout=so,stderr=se)
            replace(RUN/'active_process.json',dict(pid=p.pid,arguments=args,group=os.getpgrp()))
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
    rec=dict(arguments=args,cap_seconds=cap,elapsed_seconds=time.monotonic()-started,
             exit_code=None if p is None else p.returncode,timed_out=timed,launch_or_wait_error=error,
             stdout=out.name,stderr=err.name,stdout_sha256=digest(out),stderr_sha256=digest(err))
    write(RUN/(label+'_process.json'),rec);return rec

def collect(mode,index,process,panel):
    path=RUN/f'{mode}_case_{index}.json';record,error=read(path)
    if record is None and not path.exists():
        cps=sorted(RUN.glob(f'{mode}_checkpoint_{index}_*.json'))
        record=dict(status='partial' if process['timed_out'] else 'failed',input_index=index,mode=mode,
            panel_sha256=digest(ROOT/'panel.json'),source_case_sha256=panel['source_cases'][index]['sha256'],
            read_error=error,last_checkpoint=cps[-1].name if cps else None,
            last_checkpoint_sha256=digest(cps[-1]) if cps else None)
        write(path,record)
    return record,dict(path=path.name,sha256=digest(path) if path.exists() else None,
                       status=record.get('status') if record else 'malformed',read_error=error)

def last_result(mode,index,record):
    if record is not None and record.get('status')=='completed':return record['result'],None
    cps=sorted(RUN.glob(f'{mode}_checkpoint_{index}_*.json'))
    if cps:
        cp,error=read(cps[-1])
        if cp is not None:return cp['result'],dict(path=cps[-1].name,sha256=digest(cps[-1]))
    return None,None

def main():
    started=time.monotonic();panel,_=read(ROOT/'panel.json');power_processes=[];power_records=[];power_files=[]
    for i in range(2):
        proc=stage(['worker.py','power',str(i)],25,f'power_case_{i}');power_processes.append(proc)
        rec,ref=collect('power',i,proc,panel);power_records.append(rec);power_files.append(ref)
    controls=stage(['worker.py','controls'],5,'controls');control_record,control_error=read(RUN/'controls.json')
    powers_complete=all(good(p) for p in power_processes)
    for i,rec in enumerate(power_records):
        powers_complete=powers_complete and rec is not None and rec.get('status')=='completed'
        if powers_complete:
            r=rec['result'];powers_complete=r.get('power_phase_complete') is True and r['score_tests']==(24,96)[i] and len(r['power_rows'])==(8,32)[i]
    controls_complete=good(controls) and control_record is not None and control_record.get('status')=='completed' and control_record['result']['status']=='PASS'
    authorized=powers_complete and controls_complete
    if authorized:
        write(RUN/'readout_authorization.json',dict(score_tests=120,powers=[dict(path=x['path'],sha256=x['sha256']) for x in power_files],
              controls_sha256=digest(RUN/'controls.json'),panel_sha256=digest(ROOT/'panel.json')))
    readout_processes=[None,None];readout_files=[];cases=[]
    for i in range(2):
        rec=None;ref=None;reason=None
        if authorized:
            remaining=30-power_processes[i]['elapsed_seconds']
            if remaining>0:
                proc=stage(['worker.py','readout',str(i)],remaining,f'readout_case_{i}');readout_processes[i]=proc
                rec,ref=collect('readout',i,proc,panel)
            else:reason='combined_case_budget_exhausted'
        else:reason='all120_power_tests_and_controls_not_complete'
        if rec is not None:
            result,checkpoint=last_result('readout',i,rec)
        else:result,checkpoint=last_result('power',i,power_records[i])
        if result is None:result,checkpoint=last_result('power',i,power_records[i])
        if ref is not None:readout_files.append(ref)
        complete=rec is not None and rec.get('status')=='completed' and good(readout_processes[i])
        record=dict(input_index=i,original_input=panel['cases'][i],status='completed' if complete else 'partial',
            panel_sha256=digest(ROOT/'panel.json'),power=power_files[i],readout=ref,result=result,
            last_checkpoint=checkpoint,skip_reason=reason,
            combined_case_process_seconds=power_processes[i]['elapsed_seconds']+(readout_processes[i]['elapsed_seconds'] if readout_processes[i] else 0))
        target=RUN/f'case_{i}.json';write(target,record)
        cases.append(dict(index=i,path=target.name,sha256=digest(target),status=record['status']))
    processes=power_processes+[controls]+[p for p in readout_processes if p is not None]
    complete=all(c['status']=='completed' for c in cases) and controls_complete
    failure=any(failed(p) for p in processes) or any(x['status'] in ('failed','malformed') for x in power_files+readout_files)
    failure=failure or ((RUN/'controls.json').exists() and control_record is None)
    failure=failure or (control_record is not None and control_record.get('status')!='completed' and not controls['timed_out'])
    status='PASS' if complete else ('FAIL' if failure else 'PARTIAL')
    write(RUN/'results.json',dict(status=status,cases=cases,power_processes=power_processes,controls_process=controls,
        readout_processes=readout_processes,readout_authorized=authorized,
        authorization_sha256=digest(RUN/'readout_authorization.json') if authorized else None,
        controls_sha256=digest(RUN/'controls.json') if (RUN/'controls.json').exists() else None,controls_read_error=control_error,
        panel_sha256=digest(ROOT/'panel.json'),freeze_sha256=digest(ROOT/'freeze.json'),
        producer_envelope_seconds=time.monotonic()-started))
    write(RUN/'initial_inventory.json',inventory(RUN,{'active_process.json','outer.stdout','outer.stderr'}))
    checker=stage(['check_independent.py'],90,'checker');checked,error=read(RUN/'independent_results.json')
    passed=complete and good(checker) and checked is not None and checked.get('status')=='PASS'
    rejected=failure or checker['launch_or_wait_error'] is not None or (checked is not None and checked.get('status')=='FAIL')
    rejected=rejected or (checker['exit_code'] not in (0,None) and not checker['timed_out'] and checked is None)
    write(RUN/'panel_results.json',dict(status='PASS' if passed else ('FAIL' if rejected else 'PARTIAL'),
        checker_process=checker,checker_read_error=error,
        independent_sha256=digest(RUN/'independent_results.json') if (RUN/'independent_results.json').exists() else None,
        panel_seconds=time.monotonic()-started))
    write(RUN/'final_inventory.json',inventory(RUN,{'final_inventory.json','outer_process.json','completion.json','outer.stdout','outer.stderr'}))
    return 0 if passed else 1
if __name__=='__main__':raise SystemExit(main())
