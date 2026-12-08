"""Sequential fixed stages. A nested-process timeout aborts the entire outer group."""
import json,os,subprocess,sys,time,traceback
from pathlib import Path
from record_io import digest,write,replace,inventory
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
class Abort(Exception):pass

def stage(name,args,cap,allowed=(0,)):
    started=time.monotonic();p=None;timed=False;error=None;code=None
    stdout=RUN/f'{name}_stdout.log';stderr=RUN/f'{name}_stderr.log'
    with stdout.open('xb') as out,stderr.open('xb') as err:
        try:
            # Inherit the single outer-owned group; compiler/native descendants do too.
            p=subprocess.Popen(args,cwd=ROOT,stdout=out,stderr=err)
            replace(RUN/'active_process.json',dict(stage=name,pid=p.pid,group=os.getpgrp(),arguments=args))
            remaining=cap-(time.monotonic()-started)
            if remaining<=0:raise subprocess.TimeoutExpired(args,0)
            p.communicate(timeout=remaining);code=p.returncode
        except subprocess.TimeoutExpired:timed=True
        except Exception:error=traceback.format_exc()
    joined=p is not None and p.poll() is not None
    if joined:code=p.returncode
    record=dict(stage=name,arguments=args,cap_seconds=cap,seconds=time.monotonic()-started,exit_code=code,
                timed_out=timed,launch_or_wait_error=error,stdout=stdout.name,stderr=stderr.name,joined=joined,
                status='PASS' if not timed and error is None and joined and code in allowed else 'FAIL')
    if joined and not timed and error is None:
        record.update(stdout_sha256=digest(stdout),stderr_sha256=digest(stderr),logs_closed=True)
    else:record['logs_closed']=False
    write(RUN/f'{name}_process.json',record)
    if timed or error is not None or not joined or code not in allowed:
        write(RUN/'abort.json',dict(status='ABORT',stage=name,process=record,requires_outer_group_cleanup=True))
        raise Abort(name)
    return record

def optional_hash(name):return digest(RUN/name) if (RUN/name).is_file() else None

def main():
    begun=time.monotonic();processes=[];panel=json.loads((ROOT/'panel.json').read_text());ph=digest(ROOT/'panel.json')
    try:
        processes.append(stage('prepare',[sys.executable,'-B',str(ROOT/'stage_worker.py'),'prepare'],10))
        processes.append(stage('compile',['/usr/bin/clang++','-v','-std=c++17','-O2',str(ROOT/'producer.cpp'),'-o',str(RUN/'producer')],15))
        write(RUN/'producer_binary.json',dict(path='producer',sha256=digest(RUN/'producer'),source_sha256=digest(ROOT/'producer.cpp'),process_sha256=digest(RUN/'compile_process.json')))
        processes.append(stage('producer',[str(RUN/'producer'),str(RUN/'parameters.txt'),str(RUN),digest(RUN/'parameters.txt')],30,allowed=(0,3)))
        processes.append(stage('readout',[sys.executable,'-B',str(ROOT/'stage_worker.py'),'readout'],5))
        readout=json.loads((RUN/'readout.json').read_text());backend=json.loads((RUN/'backend_result.json').read_text())
        status='COMPLETE' if readout['status']=='COMPLETE' and backend['status']=='COMPLETE' else 'PARTIAL'
        # Results are immutable and available to the checker. Its process remains separate.
        write(RUN/'results.json',dict(status=status,panel_sha256=ph,preparation_sha256=optional_hash('preparation.json'),
            backend_sha256=optional_hash('backend_result.json'),readout_sha256=optional_hash('readout.json'),processes=processes,
            case_statuses=readout['cases'],seconds=time.monotonic()-begun,inherited_records=panel['inherited_records']))
        excluded={'initial_inventory.json','active_process.json','active_transfer.json','checker_stdout.log','checker_stderr.log',
                  'checker_process.json','independent_results.json','final_inventory.json','outer_process.json','completion.json',
                  'panel_stdout.log','panel_stderr.log'}
        inv=inventory(RUN,excluded);inv['excluded']=sorted(excluded);write(RUN/'initial_inventory.json',inv)
        process=stage('checker',[sys.executable,'-B',str(ROOT/'check_independent.py')],60,allowed=(0,3))
        check=json.loads((RUN/'independent_results.json').read_text())
        valid=status=='COMPLETE' and check['status']=='PASS' and process['exit_code']==0
        write(RUN/'panel_result.json',dict(status='PASS' if valid else 'PARTIAL',results_sha256=digest(RUN/'results.json'),
            independent_sha256=digest(RUN/'independent_results.json'),checker_process_sha256=digest(RUN/'checker_process.json'),seconds=time.monotonic()-begun))
        return 0 if valid else 3
    except Exception as exc:
        if not (RUN/'abort.json').exists():write(RUN/'abort.json',dict(status='ABORT',error=repr(exc),traceback=traceback.format_exc(),requires_outer_group_cleanup=True))
        if not (RUN/'results.json').exists():
            write(RUN/'results.json',dict(status='FAIL',panel_sha256=ph,preparation_sha256=optional_hash('preparation.json'),
                backend_sha256=optional_hash('backend_result.json'),readout_sha256=optional_hash('readout.json'),processes=processes,
                case_statuses=[],seconds=time.monotonic()-begun,inherited_records=panel['inherited_records']))
        return 2
if __name__=='__main__':raise SystemExit(main())
