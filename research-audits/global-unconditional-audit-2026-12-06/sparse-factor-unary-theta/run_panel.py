import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import publish
HERE=Path(__file__).resolve().parent
def read(p):
    if not p.exists():return None
    try:return json.loads(p.read_text())
    except Exception as e:return dict(malformed=True,error=repr(e))
def run(cmd,cap,out,label):
    start=time.perf_counter();p=subprocess.Popen(cmd,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    publish(out/'active_process.json',dict(pid=p.pid,label=label),replace=True);timeout=False
    try:stdout,stderr=p.communicate(timeout=max(0,cap-(time.perf_counter()-start)))
    except subprocess.TimeoutExpired:
        timeout=True
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    finally:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        publish(out/'active_process.json',dict(pid=None,label=None),replace=True)
    result=dict(returncode=p.returncode,timed_out=timeout,seconds=time.perf_counter()-start,cap_seconds=cap,stdout=stdout,stderr=stderr)
    publish(out/f'{label}_process.json',result);return result
def main():
    start=time.perf_counter();out=Path(sys.argv[1]);panel=read(HERE/'panel.json');frozen=read(HERE/'freeze.json')
    assert all(hashlib.sha256((HERE/p).read_bytes()).hexdigest()==h for p,h in frozen['hashes'].items())
    cases=[]
    for i,data in enumerate(panel['cases']):
        process=run([sys.executable,'-B',str(HERE/'worker.py'),str(out),str(i)],20,out,f'case_{i}')
        record=read(out/f'case_{i}.json');paths=sorted(out.glob(f'checkpoint_{i}_*.json'))
        checkpoint=read(paths[-1]) if paths and (not record or record.get('malformed')) else None
        item=dict(id=data['id'],process=process,record=record,checkpoint=checkpoint);cases.append(item)
        publish(out/f'attempt_{i}.json',item)
    publish(out/'results.json',dict(cases=cases,inherited_case_costs=panel['inherited_case_costs'],seconds_before_checker=time.perf_counter()-start))
    checked=run([sys.executable,'-B',str(HERE/'check_independent.py'),str(out)],45,out,'checker')
    verification=read(out/'independent_results.json')
    passed=all(x['process']['returncode']==0 and not x['process']['timed_out'] and x['record'] and x['record'].get('status')=='completed' for x in cases)
    passed=bool(passed and checked['returncode']==0 and verification and verification.get('status')=='PASS')
    publish(out/'completion.json',dict(status='PASS' if passed else 'PARTIAL',seconds=time.perf_counter()-start,verification=verification))
    return int(not passed)
if __name__=='__main__':raise SystemExit(main())
