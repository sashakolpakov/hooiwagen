import subprocess,sys,time,traceback
from pathlib import Path
from prepare import prepare
from record_io import read,sha,write
HERE=Path(__file__).resolve().parent
def process(command,deadline,out,label):
    started=time.perf_counter();timed_out=False;code=None
    with (out/(label+'.stdout')).open('xb') as stdout,(out/(label+'.stderr')).open('xb') as stderr:
        remaining=deadline-time.perf_counter()
        if remaining<=0:timed_out=True
        else:
            p=subprocess.Popen(command,cwd=HERE,stdout=stdout,stderr=stderr)
            try:code=p.wait(timeout=max(0,deadline-time.perf_counter()))
            except subprocess.TimeoutExpired:p.kill();code=p.wait();timed_out=True
    record=dict(command=command,returncode=code,timed_out=timed_out,seconds=time.perf_counter()-started)
    write(out/(label+'_process.json'),record);return record
def readable(path):
    if not path.exists():return None
    try:return read(path)
    except Exception as error:return dict(malformed=True,error=repr(error))
def main():
    started=time.perf_counter();deadline=started+116;out=Path(sys.argv[1]);record=dict(process_status='FAIL')
    try:
        prep=prepare(out);record['preparation_sha256']=sha(out/'prepare.json')
        compiler=process(['c++','-O3','-std=c++17',str(HERE/'backend.cpp'),'-o',str(out/'backend')],deadline,out,'compile')
        record['compile']=compiler
        if compiler['returncode']!=0 or compiler['timed_out']:raise RuntimeError('producer compilation failed or timed out')
        record['binary_sha256']=sha(out/'backend')
        remaining=deadline-time.perf_counter()
        if remaining<=0:raise RuntimeError('producer budget exhausted before traversal')
        command=[str(out/'backend'),str(out/'parameters.txt'),str(out),str(remaining)]+[a['path'] for a in prep['arrays']]
        backend=process(command,deadline,out,'backend');record['backend_process']=backend
        result=readable(out/'backend_result.json');record['backend']=result
        record['checkpoint']=readable(out/'backend_checkpoint.json')
        record['outputs']={name:dict(sha256=sha(out/name),bytes=(out/name).stat().st_size)
                           for name in ('anchors.bits','ranks.u32') if (out/name).exists()}
        ok=backend['returncode']==0 and not backend['timed_out'] and result and not result.get('malformed') and result['status']!='FAIL'
        record['process_status']='PASS' if ok else 'FAIL'
    except Exception as error:record.update(error=repr(error),traceback=traceback.format_exc())
    record['seconds']=time.perf_counter()-started;write(out/'result.json',record)
    return int(record['process_status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
