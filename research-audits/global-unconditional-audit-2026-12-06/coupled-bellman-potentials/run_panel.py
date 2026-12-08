import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
from record_io import write
from worker import inventory,read
HERE=Path(__file__).resolve().parent
def run(command,seconds,out,label):
    started=time.perf_counter();p=subprocess.Popen(command,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    write(out/'active_process.json',dict(pid=p.pid,label=label),exclusive=False);timed_out=False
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
    value=dict(command=command,returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr);write(out/(label+'_process.json'),value);return value
def main():
    started=time.perf_counter();out=Path(sys.argv[1]);freeze=read(HERE/'freeze.json');assert all(hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest for name,digest in freeze['hashes'].items())
    compile_started=time.perf_counter();compiled=[]
    for name in ('backend','independent_backend'):
        left=30-(time.perf_counter()-compile_started)
        if left<=0:break
        value=run(['c++','-std=c++17','-O3','-DNDEBUG',str(HERE/(name+'.cpp')),'-o',str(out/name)],left,out,'compile_'+name);compiled.append(value)
        if value['returncode'] or value['timed_out']:break
    compile_ok=len(compiled)==2 and all(v['returncode']==0 and not v['timed_out'] for v in compiled)
    write(out/'compilation.json',dict(status='PASS' if compile_ok else 'FAIL',seconds=time.perf_counter()-compile_started,processes=compiled,
        binaries={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (out/'backend',out/'independent_backend') if p.exists()}))
    if not compile_ok:write(out/'completion.json',dict(status='PARTIAL',reason='compilation failed',seconds=time.perf_counter()-started));return 1
    worker=run([sys.executable,'-B',str(HERE/'worker.py'),str(out)],45,out,'worker')
    record=read(out/'result.json');summary=dict(worker=worker,record=record,preparation=read(out/'preparation.json'),preparation_checkpoint=read(out/'preparation_checkpoint.json'),seconds_before_checker=time.perf_counter()-started)
    summary.update(inventory(out));write(out/'results.json',summary)
    checker=run([sys.executable,'-B',str(HERE/'check_independent.py'),str(out)],60,out,'checker');verification=read(out/'independent_results.json')
    ok=worker['returncode']==0 and record and record.get('process_status')=='PASS' and checker['returncode']==0 and verification and verification.get('status')=='PASS'
    write(out/'completion.json',dict(status='PASS' if ok else 'PARTIAL',seconds=time.perf_counter()-started,checker=checker));return int(not ok)
if __name__=='__main__':raise SystemExit(main())
