"""One fixed preparation, search and independent replay; preserve partials."""
import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write,read
HERE=Path(__file__).resolve().parent

def run(command,out,limit):
    started=time.perf_counter();timed=False
    p=subprocess.Popen(command,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    write(out/'active_process.json',{'pid':p.pid,'command':command},replace=True)
    try:stdout,stderr=p.communicate(timeout=max(.001,limit-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed=True
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    finally:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        write(out/'active_process.json',{'pid':None},replace=True)
    return dict(command=command,returncode=p.returncode,timed_out=timed,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr)

def inventory(out,final=False):
    omitted={'final_inventory.json','process.json','completion.json'}
    if not final:omitted|={'artifact_inventory.json','results.json','independent_results.json','checker_process.json','active_process.json'}
    return {str(p.relative_to(out)):dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        for p in sorted(out.rglob('*')) if p.is_file() and p.name not in omitted}

def main():
    started=time.perf_counter();out=Path(sys.argv[1]);prep=run([sys.executable,'-B',str(HERE/'prepare_worker.py'),str(out)],out,5)
    write(out/'preparation_process.json',prep)
    producer=None
    if prep['returncode']==0 and not prep['timed_out'] and (out/'prepare.json').exists():
        producer=run([sys.executable,'-B',str(HERE/'worker.py'),str(out)],out,30)
        write(out/'producer_process.json',producer)
    record=read(out/'producer.json');checkpoint=read(out/'search_checkpoint.json')
    artifacts=inventory(out);write(out/'artifact_inventory.json',artifacts)
    results=dict(preparation=prep,producer=producer,preparation_record=read(out/'prepare_record.json'),
        record=record,checkpoint=checkpoint,artifact_inventory=artifacts,
        input_sha256=hashlib.sha256((HERE/'input.json').read_bytes()).hexdigest(),
        seconds_before_checker=time.perf_counter()-started)
    write(out/'results.json',results)
    checker=run([sys.executable,'-B',str(HERE/'check_independent.py'),str(out)],out,60)
    write(out/'checker_process.json',checker)
    independent=read(out/'independent_results.json')
    passed=(prep['returncode']==0 and not prep['timed_out'] and producer is not None and
        producer['returncode']==0 and not producer['timed_out'] and checker['returncode']==0 and
        not checker['timed_out'] and isinstance(independent,dict) and independent.get('status')=='PASS')
    write(out/'final_inventory.json',inventory(out,final=True))
    validated_upper=independent.get('validated_upper_bound',45) if isinstance(independent,dict) else 45
    if passed and isinstance(record,dict):validated_upper=record['upper_bound']
    write(out/'completion.json',dict(status='PASS' if passed else 'PARTIAL',seconds=time.perf_counter()-started,
        independent_status=independent.get('status') if isinstance(independent,dict) else None,
        mathematical_status=record.get('status') if passed and isinstance(record,dict) else 'UNKNOWN',
        lower_bound=record.get('lower_bound',34) if passed and isinstance(record,dict) else 34,
        upper_bound=validated_upper))
    return int(not passed)
if __name__=='__main__':raise SystemExit(main())
