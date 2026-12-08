"""Fixed process budgets; every completed or interrupted outcome is retained."""
import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def run(command,seconds,out,label):
    started=time.perf_counter();p=subprocess.Popen(command,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    write(out/'active_process.json',dict(pid=p.pid,label=label),exclusive=False)
    timed_out=False
    try:stdout,stderr=p.communicate(timeout=max(0,seconds-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed_out=True
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    finally:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        write(out/'active_process.json',dict(pid=None,label=None),exclusive=False)
    record=dict(label=label,returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr)
    write(out/(label+'_process.json'),record);return record
def read(path):
    if not path.exists():return None
    try:return json.loads(path.read_text())
    except Exception as e:return dict(malformed=True,error=repr(e),path=str(path))
def main():
    started=time.perf_counter();out=Path(sys.argv[1]);panel=json.loads((HERE/'panel.json').read_text());records=[]
    freeze=json.loads((HERE/'freeze.json').read_text())
    assert all(hashlib.sha256((HERE/path).read_bytes()).hexdigest()==digest for path,digest in freeze['hashes'].items())
    for index,data in enumerate(panel['cases']):
        p=run([sys.executable,'-B',str(HERE/'worker.py'),str(index),str(out)],30,out,f'case_{index}')
        result=read(out/f'case_{index}.json');checkpoint=read(out/f'checkpoint_{index}.json')
        records.append(dict(id=data['id'],process=p,record=result,checkpoint=checkpoint if result is None or result.get('malformed') or result.get('process_status')!='PASS' else None))
        write(out/'partial_report.json',dict(cases=records,seconds=time.perf_counter()-started),exclusive=False)
    report=dict(cases=records,seconds_before_checker=time.perf_counter()-started,
        inherited_metric_preparation_seconds=sum(x['source']['old_metric_preparation_seconds'] for x in panel['cases']),
        inherited_full_worker_process_seconds=sum(x['source']['old_worker_process_seconds'] for x in panel['cases']),
        inherited_fixture_and_seal_seconds=panel['inherited_fixture_and_seal_seconds'],
        inherited_cost_scope=panel['inherited_cost_scope'])
    write(out/'results.json',report)
    check=run([sys.executable,'-B',str(HERE/'check_independent.py'),str(out)],90,out,'checker')
    verification=read(out/'independent_results.json')
    passed=all(x['process']['returncode']==0 and x['record'] and x['record'].get('process_status')=='PASS' for x in records) and check['returncode']==0 and verification and verification.get('status')=='PASS'
    write(out/'completion.json',dict(status='PASS' if passed else 'PARTIAL',checker_process=check,seconds=time.perf_counter()-started,verification=verification))
    return int(not passed)
if __name__=='__main__':raise SystemExit(main())
