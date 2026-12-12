"""One producer and one independent checker, with separate startup-aware caps."""
import json,os,signal,subprocess,sys,tempfile,time
from pathlib import Path
from record_io import write,inventory
def active(path,pid):
    fd,tmp=tempfile.mkstemp(prefix='.active.',dir=path.parent)
    with os.fdopen(fd,'w') as f:
        json.dump({'pid':pid},f); f.flush(); os.fsync(f.fileno())
    os.replace(tmp,path)
def launch(root,script,stem,seconds):
    start=time.perf_counter(); run=root/'run'; p=None; timed=False; failure=None
    with (run/f'{stem}.stdout').open('xb') as out,(run/f'{stem}.stderr').open('xb') as err:
        try:
            # Workers spawn no subprocesses. Inherit the panel's group so the
            # outer deadline also covers the spawn/registration interval.
            p=subprocess.Popen([sys.executable,'-B',str(root/script)],cwd=root,stdout=out,stderr=err)
            active(run/'active_process.json',p.pid)
            try: p.wait(timeout=max(.001,seconds-(time.perf_counter()-start)))
            except subprocess.TimeoutExpired:
                timed=True
                try: p.kill()
                except ProcessLookupError: pass
                p.wait()
        except Exception as error:
            failure=repr(error); err.write((failure+'\n').encode())
        finally:
            if p is not None and p.poll() is None:
                try: p.kill()
                except ProcessLookupError: pass
                p.wait()
            active(run/'active_process.json',None)
    record={'script':script,'cap_seconds':seconds,'seconds':time.perf_counter()-start,'exit_code':p.returncode if p is not None else None,'timed_out':timed,'launch_or_wait_error':failure}
    write(run/f'{stem}_process.json',record); return record
def main():
    root=Path(__file__).resolve().parent; run=root/'run'; started=time.perf_counter()
    producer=launch(root,'worker.py','producer',15)
    write(run/'initial_inventory.json',inventory(run,{'active_process.json'}))
    checker=launch(root,'check_independent.py','checker',15)
    independent=None; malformed=None
    try: independent=json.loads((run/'independent_results.json').read_text())
    except (OSError,ValueError) as error: malformed=str(error)
    good=all(r['exit_code']==0 and not r['timed_out'] and r['launch_or_wait_error'] is None for r in (producer,checker)) and independent is not None and independent.get('status')=='PASS'
    write(run/'final_inventory.json',inventory(run,{'final_inventory.json','completion.json','outer_process.json'}))
    write(run/'completion.json',{'status':'PASS' if good else 'PARTIAL_OR_FAILED','producer':producer,'checker':checker,'independent_status':independent.get('status') if independent else None,'malformed_or_missing':malformed,'panel_seconds':time.perf_counter()-started})
    return 0 if good else 2
if __name__=='__main__': sys.exit(main())
