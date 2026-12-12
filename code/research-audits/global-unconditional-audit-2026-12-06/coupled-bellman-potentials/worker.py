import hashlib,json,subprocess,sys,time,traceback
from pathlib import Path
from record_io import write
from prepare import prepare
HERE=Path(__file__).resolve().parent
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):
    if not path.exists():return None
    try:return json.loads(path.read_text())
    except Exception as e:return dict(malformed=True,error=repr(e))
def inventory(out):
    arrays=[dict(name=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(out.glob('pass_*.u16'))]
    passes=[]
    for p in sorted(out.glob('pass_*.json')):
        data=read(p)
        if data and not data.get('malformed'):
            path=out/data['array'];data['array_sha256']=sha(path) if path.exists() else None
        passes.append(data)
    return dict(arrays=arrays,passes=passes,backend_checkpoint=read(out/'backend_checkpoint.json'),backend_error=read(out/'backend_error.json'),
                backend_setup=read(out/'backend_setup.json'),controls=read(out/'controls.json'))
def main():
    started=time.perf_counter();out=Path(sys.argv[1]);inp=json.loads((HERE/'input.json').read_text());record=dict(input_sha256=sha(HERE/'input.json'))
    try:
        prep=prepare(inp,lambda value:write(out/'preparation_checkpoint.json',value,exclusive=False));write(out/'preparation.json',prep);record['preparation']=prep
        backend=None
        if prep.get('ready'):
            values=[prep['n'],prep['Q'],prep['D'],prep['cap'],prep['X'],4]+prep['U_coeff']+prep['V_coeff']
            with (out/'config.txt').open('x') as f:f.write(' '.join(map(str,values))+'\n')
            record['config_sha256']=sha(out/'config.txt');remaining=max(0,43-(time.perf_counter()-started))
            begin=time.perf_counter();p=subprocess.Popen([str(out/'backend'),str(out/'config.txt'),str(out),str(remaining)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
            timed_out=False
            try:stdout,stderr=p.communicate(timeout=max(0,44-(time.perf_counter()-started)))
            except subprocess.TimeoutExpired:
                timed_out=True;p.kill();stdout,stderr=p.communicate()
            backend=dict(returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-begin,stdout=stdout,stderr=stderr)
            write(out/'backend_process.json',backend)
        record.update(inventory(out));record['backend_process']=backend
        passing=any(p and not p.get('malformed') and p.get('passing') for p in record['passes'])
        record.update(status='EXACT' if prep['status']=='EXACT' or passing else 'UNKNOWN',incumbent=prep['incumbent'],witness=prep['witness'])
        if record['status']=='EXACT':record['minimum']=prep['incumbent']
        record['process_status']='PASS' if backend is None or (backend['returncode']==0 and not backend['timed_out']) else 'PARTIAL'
    except Exception as e:record.update(process_status='FAIL',error=repr(e),traceback=traceback.format_exc())
    record['seconds']=time.perf_counter()-started;write(out/'result.json',record);return int(record['process_status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
