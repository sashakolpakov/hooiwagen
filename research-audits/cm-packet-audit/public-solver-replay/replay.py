"""Replay the peer's unchanged sources on self-contained public inputs in temporary directories."""
import concurrent.futures,gzip,hashlib,json,os,shutil,subprocess,sys,tempfile,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
ROOT=BASE.parents[1]
SRC=ROOT/'research-audits/odd-graph-block-distance'
SOURCES=['solve_public.py','complete_frames.py','phase_division.py','verify_frame.py','certify.py','phase_collision_rows.py']
CASES=[('original',BASE/'odd-graph-512-lll/public.gp.gz',BASE/'klein-basis-overhead/original-public-action.npy.gz')]
for seed in (20261206512401,20261206512402,20261206512403):
    data=BASE/'rounded-gs-scramble-holdout/data'
    CASES.append((str(seed),data/f'{seed}.public.npy.gz',data/f'{seed}.public-J.npy.gz'))
def sha(b):return hashlib.sha256(b).hexdigest()
def save(name,data):
    with (HERE/name).open('xb') as f:f.write(data if isinstance(data,bytes) else (json.dumps(data,indent=2)+'\n').encode())
GUARD="""
import atexit,os,sys
root=os.environ['REPLAY_REPO']+'/'
basedir=os.path.realpath(os.getcwd())+'/'
opened=set();prohibited=[]
def guard(event,args):
    if event!='open' or not isinstance(args[0],(str,bytes)):return
    name=os.path.realpath(os.fsdecode(args[0]))
    if name.startswith(root):
        prohibited.append(name);raise PermissionError('Repository reads unavailable in isolated public replay')
    if name.startswith(basedir):
        opened.add(name[len(basedir):])
sys.addaudithook(guard)
@atexit.register
def report():
    import json
    print('AUDITED_FILE_OPENS '+json.dumps({'local':sorted(opened),'forbidden':prohibited}),file=sys.stderr,flush=True)
"""
def case(args,source):
    name,g,j=args
    with tempfile.TemporaryDirectory() as temp:
        t=Path(temp)
        for f,b in source.items():(t/f).write_bytes(b)
        (t/'sitecustomize.py').write_text(GUARD)
        gram_name='gram.gp.gz' if '.gp.' in g.name else 'gram.npy.gz'
        (t/gram_name).write_bytes(g.read_bytes());(t/'action.npy.gz').write_bytes(j.read_bytes())
        cmd=[sys.executable,'-B','solve_public.py',gram_name,'action.npy.gz']
        env={**os.environ,'PYTHONPATH':str(t),'REPLAY_REPO':str(ROOT)}
        st=time.monotonic()
        try:
            p=subprocess.run(cmd,cwd=t,env=env,capture_output=True,timeout=120);rc=p.returncode;out=p.stdout;err=p.stderr
        except subprocess.TimeoutExpired as e:rc='timeout';out=e.stdout or b'';err=e.stderr or b''
        elapsed=time.monotonic()-st
        save(name+'.stdout.json',out);save(name+'.stderr.txt',err)
        row=dict(case=name,command=cmd,wall_seconds=elapsed,exit=rc,gram_path=str(g.relative_to(ROOT)),action_path=str(j.relative_to(ROOT)),
                 gram_sha256=sha(gzip.decompress(g.read_bytes())),action_sha256=sha(gzip.decompress(j.read_bytes())),
                 stdout_sha256=sha(out),stderr_sha256=sha(err),status='incomplete')
        try:
            parsed=json.loads(out)
            prefix='AUDITED_FILE_OPENS ';log=[l[len(prefix):] for l in err.decode().splitlines() if l.startswith(prefix)]
            assert len(log)==1;opens=json.loads(log[0]);row['file_opens']=opens
            assert not opens['forbidden'] and set(v for v in opens['local'] if v.endswith('.gz'))=={gram_name,'action.npy.gz'}
            if rc==0 and parsed.get('certificate',{}).get('signed_shortest_vectors')==2048:
                row['status']='certified'
            elif rc==2 and parsed['status'].startswith('declined'):row['status']='inconclusive decline'
            row['solver']=parsed
        except Exception as e:row['parse_or_scope_error']=repr(e)
        print(name,row['status'],elapsed,flush=True)
        return row
def main():
    paths={n:SRC/n for n in SOURCES}
    source={k:p.read_bytes() for k,p in paths.items()}
    before={k:sha(b) for k,b in source.items()}
    save('source-before.json',before)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(case,c,source) for c in CASES];rows=[j.result() for j in jobs]
    after={k:sha(p.read_bytes()) for k,p in paths.items()}
    save('results.json',dict(before_sha256=before,after_sha256=after,source_unchanged=before==after,wall_limit_seconds_per_case=120,max_concurrent=2,cases=rows))
if __name__=='__main__':main()
