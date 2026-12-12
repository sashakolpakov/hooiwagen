"""One outer-owned process group, unconditional cleanup, then immutable inventory."""
import json,os,signal,subprocess,sys,time,traceback
from pathlib import Path
from record_io import digest,write,inventory
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'

def kill_group(p):
    if p is not None:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass

def main():
    started=time.monotonic();RUN.mkdir(exist_ok=False)
    p=None;timed=False;error=None;code=None;verified=0;source_seconds=None
    stdout=RUN/'panel_stdout.log';stderr=RUN/'panel_stderr.log'
    with stdout.open('xb') as out,stderr.open('xb') as err:
        try:
            seal=json.loads((ROOT/'seal_process.json').read_text());assert seal['status']=='PASS' and seal['freeze_sha256']==digest(ROOT/'freeze.json')
            frozen=json.loads((ROOT/'freeze.json').read_text());assert frozen['status']=='SEALED'
            for item in frozen['files']:
                path=ROOT/item['path'];assert path.stat().st_size==item['bytes'] and digest(path)==item['sha256'];verified+=1
            source_seconds=time.monotonic()-started
            write(RUN/'source_verification.json',dict(status='PASS',freeze_sha256=digest(ROOT/'freeze.json'),panel_sha256=digest(ROOT/'panel.json'),
                seal_process_sha256=digest(ROOT/'seal_process.json'),verified_files=verified,seconds=source_seconds))
            remaining=130-(time.monotonic()-started)
            if remaining<=0:raise subprocess.TimeoutExpired(['run_panel.py'],0)
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/'run_panel.py')],cwd=ROOT,stdout=out,stderr=err,start_new_session=True)
            remaining=130-(time.monotonic()-started)
            if remaining<=0:raise subprocess.TimeoutExpired(p.args,0)
            p.communicate(timeout=remaining);code=p.returncode
        except subprocess.TimeoutExpired:timed=True
        except Exception:error=traceback.format_exc()
        finally:
            # Kill the known group even after leader exit: no descendant registration race.
            kill_group(p)
            if p is not None:p.wait();code=p.returncode
    cleanup_seconds=time.monotonic()-started
    def optional(name):return digest(RUN/name) if (RUN/name).is_file() else None
    valid=not timed and error is None and code==0
    if valid:
        try:
            pr=json.loads((RUN/'panel_result.json').read_text());ir=json.loads((RUN/'independent_results.json').read_text())
            valid=pr['status']=='PASS' and ir['status']=='PASS' and pr['independent_sha256']==digest(RUN/'independent_results.json')
        except Exception:error=traceback.format_exc();valid=False
    # Only after group cleanup, so compilers/native writers cannot mutate the inventory.
    inv_started=time.monotonic();excluded={'final_inventory.json','outer_process.json','completion.json'}
    inv=inventory(RUN,excluded);inv.update(excluded=sorted(excluded),acquired_after_group_cleanup=True)
    write(RUN/'final_inventory.json',inv);inventory_seconds=time.monotonic()-inv_started
    elapsed=time.monotonic()-started
    if elapsed>130:timed=True;valid=False
    partial=not timed and error is None and code==3
    record=dict(status='PASS' if valid else 'PARTIAL' if partial else 'FAIL',cap_seconds=130,outer_seconds=elapsed,
        through_cleanup_seconds=cleanup_seconds,final_inventory_seconds=inventory_seconds,source_verification_seconds=source_seconds,
        exit_code=code,timed_out=timed,launch_or_wait_error=error,stdout=stdout.name,stderr=stderr.name,
        stdout_sha256=digest(stdout),stderr_sha256=digest(stderr),group_cleanup_attempted=p is not None,
        freeze_sha256=digest(ROOT/'freeze.json') if (ROOT/'freeze.json').is_file() else None,
        results_sha256=optional('results.json'),independent_sha256=optional('independent_results.json'),final_inventory_sha256=digest(RUN/'final_inventory.json'))
    write(RUN/'outer_process.json',record)
    write(RUN/'completion.json',dict(status=record['status'],outer_process_sha256=digest(RUN/'outer_process.json'),
        final_inventory_sha256=digest(RUN/'final_inventory.json'),results_sha256=record['results_sha256'],independent_sha256=record['independent_sha256']))
    print(json.dumps(record));return 0 if valid else 3 if partial else 2
if __name__=='__main__':raise SystemExit(main())
