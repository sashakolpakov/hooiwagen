"""Independent reproduction of an archived, post hoc extension in a clean temporary layout."""
import gzip,hashlib,io,json,os,subprocess,sys,tempfile,time
from pathlib import Path
from replay import BASE,ROOT,SRC,GUARD
HERE=Path(__file__).resolve().parent
EXT=SRC/'holdout-401-pairs';DATA=BASE/'rounded-gs-scramble-holdout/data'
SEED='20261206512401'
def sha(b):return hashlib.sha256(b).hexdigest()
def put(n,v):
    with (HERE/('401-extension-audit.'+n)).open('xb') as o:o.write(v if isinstance(v,bytes) else (json.dumps(v,indent=2)+'\n').encode())
def main():
    mf=(EXT/'manifest.json').read_bytes();m=json.loads(mf)
    paths={}
    for f in m['sha256']:
        paths[f]=next(p/f for p in (EXT,SRC,DATA) if (p/f).is_file())
    hashes={f:sha(p.read_bytes()) for f,p in paths.items()};assert hashes==m['sha256']
    r=dict(source_and_input_hashes_match_manifest=True,manifest_sha256=sha(mf),before_sha256=hashes,cap=120)
    with tempfile.TemporaryDirectory() as wd:
        t=Path(wd);pkg=t/'research-audits/odd-graph-block-distance';case=pkg/'holdout-401-pairs'
        inputs=t/'research-audits/cm-packet-audit/rounded-gs-scramble-holdout/data'
        case.mkdir(parents=True);inputs.mkdir(parents=True)
        for f,p in paths.items():
            dest=case if p.parent==EXT else (pkg if p.parent==SRC else inputs)
            (dest/f).write_bytes(p.read_bytes())
        (case/'manifest.json').write_bytes(mf);(t/'sitecustomize.py').write_text(GUARD)
        env={**os.environ,'PYTHONPATH':str(t),'REPLAY_REPO':str(ROOT)}
        cmd=[sys.executable,'-B',str((case/'run.py').relative_to(t)),'run']
        st=time.monotonic()
        try:
            run=subprocess.run(cmd,cwd=t,env=env,capture_output=True,timeout=120)
            rc,out,err=run.returncode,run.stdout,run.stderr
        except subprocess.TimeoutExpired as e:rc,out,err='timeout',e.stdout or b'',e.stderr or b''
        r.update(command=cmd,wall_seconds=time.monotonic()-st,returncode=rc)
        put('stdout.json',out);put('stderr.txt',err)
        if rc==0:
            rec=json.loads(out);assert rec==json.loads((case/'result.json').read_bytes())
            previous=json.loads((EXT/'result.json').read_bytes())
            compact=lambda d:{k:v for k,v in d.items() if k!='seconds'}
            r['all_nontiming_fields_match']=compact(rec)==compact(previous)
            new=(case/'full-frame.npy.gz').read_bytes();old=(EXT/'full-frame.npy.gz').read_bytes()
            r['npy_frame_sha256']=sha(gzip.decompress(new));r['frame_bytes_identical']=new==old
            assert r['all_nontiming_fields_match'] and r['frame_bytes_identical'] and r['npy_frame_sha256']==rec['frame_sha256']
            prefix='AUDITED_FILE_OPENS ';opens=[json.loads(l[len(prefix):]) for l in err.decode().splitlines() if l.startswith(prefix)]
            assert len(opens)==1 and not opens[0]['forbidden']
            r['logged_opens']=opens[0]
            r['public_input_sha256']={n:sha(gzip.decompress((inputs/n).read_bytes())) for n in (SEED+'.public.npy.gz',SEED+'.public-J.npy.gz')}
        r['after_sha256']={f:sha(p.read_bytes()) for f,p in paths.items()};r['all_frozen_files_unchanged']=r['after_sha256']==hashes
    put('json',r);print(rc,r['wall_seconds'],r.get('all_nontiming_fields_match'),r.get('frame_bytes_identical'))
if __name__=='__main__':main()
