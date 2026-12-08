"""One immutable 195-second run with unconditional known-group cleanup."""
import json,os,signal,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
def main():
    started=time.monotonic();run=ROOT/'run';run.mkdir(exist_ok=False)
    p=None;timed=False;error=None;panel=None;out=run/'outer.stdout';err=run/'outer.stderr'
    with out.open('xb') as so,err.open('xb') as se:
        try:
            freeze=json.loads((ROOT/'freeze.json').read_text())
            for item in freeze['files']:assert digest(ROOT/item['path'])==item['sha256']
            p=subprocess.Popen([sys.executable,'-B',str(ROOT/'run_panel.py')],cwd=ROOT,stdout=so,stderr=se,start_new_session=True)
            try:p.communicate(timeout=max(.001,195-(time.monotonic()-started)))
            except subprocess.TimeoutExpired:
                timed=True
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                p.communicate()
        except BaseException as exc:error=repr(exc);traceback.print_exc()
        finally:
            if p is not None:
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                if p.poll() is None:p.wait()
    read_error=None
    try:panel=json.loads((run/'panel_results.json').read_text())
    except BaseException as exc:read_error=repr(exc)
    good=p is not None and p.returncode==0 and not timed and error is None and panel is not None and panel.get('status')=='PASS'
    status='PASS' if good else ('PARTIAL' if timed or (panel is not None and panel.get('status')=='PARTIAL') else 'FAIL')
    record=dict(status=status,cap_seconds=195,outer_seconds=time.monotonic()-started,
                exit_code=None if p is None else p.returncode,timed_out=timed,launch_or_wait_error=error,
                panel_read_error=read_error,freeze_sha256=digest(ROOT/'freeze.json'),
                stdout_sha256=digest(out),stderr_sha256=digest(err),
                panel_results_sha256=digest(run/'panel_results.json') if (run/'panel_results.json').exists() else None)
    write(run/'outer_process.json',record)
    write(run/'completion.json',dict(status=record['status'],outer_process_sha256=digest(run/'outer_process.json')))
    print(json.dumps(record,sort_keys=True));return 0 if good else 1
if __name__=='__main__':raise SystemExit(main())
