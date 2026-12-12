"""One unchanged public LLL call with an explicit stack ceiling and child rusage."""
import ast,gzip,hashlib,json,os,platform,signal,subprocess,sys,tempfile,time,traceback
from pathlib import Path
import numpy as np
import psutil
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE))
import replay as original

SOURCE_HASH='3163154fcac376b677daae57930547cc968c178005c01986455c27aa6f3496eb'
PUBLIC_HASH='5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69'
CMD=['gp','-q','-f','-s','768000000','--default','parisizemax=4000000000']
CODE=b'print("PUBLIC_GRAM_LOADED");\nU=qflllgram(G);\nprint("LLL_DONE");\nfor(j=1,matsize(U)[2],print("C ",Vec(U[,j])));\nquit;\n'
def sha(raw):return hashlib.sha256(raw).hexdigest()
def save(name,val):
    b=val if isinstance(val,bytes) else json.dumps(val,separators=(',',':')).encode()+b'\n'
    if name.endswith('.gz'):b=gzip.compress(b,mtime=0)
    with (HERE/name).open('xb') as o:o.write(b)
def memory():
    m=psutil.virtual_memory()
    return {'total':m.total,'available':m.available}
def vmstat():
    r=subprocess.run(['vm_stat'],capture_output=True,text=True,timeout=3)
    return {k:int(v.strip(' .')) for k,v in (s.split(':',1) for s in r.stdout.splitlines() if ':' in s) if k in ('Swapouts','Swapins','Pageouts')}
def run(payload):
    res=dict(command=CMD,pre_memory=memory(),pre_vmstat=vmstat())
    if res['pre_memory']['available']<8*1024**3:
        res['status']='unsuitable-before-launch';return res,None
    with tempfile.TemporaryFile() as inp,tempfile.TemporaryFile() as out,tempfile.TemporaryFile() as err:
        inp.write(payload+CODE);inp.seek(0);start=time.monotonic()
        child=subprocess.Popen(CMD,stdin=inp,stdout=out,stderr=err)
        reason=None;least=res['pre_memory']['available'];peak_sample=0;ns=0
        while True:
            pid,status,usage=os.wait4(child.pid,os.WNOHANG)
            if pid:break
            now=time.monotonic();avail=memory()['available'];least=min(least,avail);ns+=1
            try:peak_sample=max(peak_sample,psutil.Process(child.pid).memory_info().rss)
            except (psutil.AccessDenied,psutil.NoSuchProcess,OSError):pass
            if now-start>=120 or avail<4*1024**3:
                reason='wall-timeout' if now-start>=120 else 'memory-pressure'
                child.kill();pid,status,usage=os.wait4(child.pid,0);break
            time.sleep(min(.25,max(0,120-(time.monotonic()-start))))
        child.returncode=os.waitstatus_to_exitcode(status)
        seconds=time.monotonic()-start;out.seek(0);err.seek(0);stdout=out.read();stderr=err.read()
    save('lll.stdout.gz',stdout);save('lll.stderr.gz',stderr)
    lines=stdout.splitlines();col=[l[2:] for l in lines if l.startswith(b'C ')]
    res.update(status=reason or ('complete' if child.returncode==0 and len(col)==1024 else 'error'),
               seconds=seconds,child_returncode=child.returncode,peak_rss_bytes=usage.ru_maxrss if platform.system()=='Darwin' else usage.ru_maxrss*1024,
               psutil_peak_rss_sample_bytes=peak_sample,minimum_available_bytes=least,pressure_polls=ns,
               system_cpu_seconds=usage.ru_stime,user_cpu_seconds=usage.ru_utime,
               public_gram_loaded=b'PUBLIC_GRAM_LOADED' in lines,lll_done_marker=b'LLL_DONE' in lines,
               columns_output=len(col),post_memory=memory(),post_vmstat=vmstat(),stderr=stderr.decode(errors='replace'))
    return res,col if res['status']=='complete' else None
def main():
    pub=gzip.decompress((BASE/'public.gp.gz').read_bytes());assert sha(pub)==PUBLIC_HASH
    assert sha((BASE/'replay.py').read_bytes())==SOURCE_HASH
    assert repr(CODE)[2:-1] in (BASE/'replay.py').read_text()
    manifest={'command':CMD,'wall_seconds':120,'audit_seconds':60,'decompressed_public_sha256':PUBLIC_HASH,
        'original_replay_sha256':SOURCE_HASH,'public_suffix_sha256':sha(CODE),
        'sources':{n:sha((HERE/n).read_bytes()) for n in ('retry.py','PROTOCOL.md')}}
    if sys.argv[1]=='freeze':
        save('manifest.json',manifest);print(sha((HERE/'manifest.json').read_bytes()));return
    assert sys.argv[1]=='run' and json.loads((HERE/'manifest.json').read_bytes())==manifest
    assert not (HERE/'results.json').exists()
    r={};t=time.monotonic()
    try:
        runres,columns=run(pub);r.update(lll=runres,status=runres['status'])
        if columns is None:r['native_evaluation']='untested without a complete public basis'
        else:
            start=time.monotonic()
            with original.limit(60):
                G=np.vstack([np.fromstring(s.split(b'=[')[1][:-2],dtype=np.int64,sep=',') for s in pub.splitlines()[1:]])
                assert G.shape==(1024,1024)
                cols=[ast.literal_eval(l.decode()) for l in columns]
                r['native_evaluation']=original.audit(G,cols)
            r['audit_seconds']=time.monotonic()-start
    except Exception as e:r.update(status='audit_timeout' if isinstance(e,TimeoutError) else 'error',reason=repr(e),traceback=traceback.format_exc())
    r['total_seconds']=time.monotonic()-t;save('results.json',r)
    print(json.dumps({k:v for k,v in r.items() if k!='native_evaluation'}),flush=True)
if __name__=='__main__':main()
