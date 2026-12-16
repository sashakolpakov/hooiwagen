"""Run an unrestricted PARI/GP qfminim call on the saved rank-60 coefficient basis."""
import ast
import gzip
import hashlib
import json
from pathlib import Path
import re
import resource
import subprocess
import sys
import time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
fixture = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent/'cases.json.gz'
flag = int(sys.argv[1])
assert flag in (0,2)
def sha(data): return hashlib.sha256(data).hexdigest()
def ints(text): return list(map(int,re.findall(r'-?\d+',text)))
def set_limit(): resource.setrlimit(resource.RLIMIT_CPU,(120,121))
def clock():
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    return u.ru_utime+u.ru_stime
start = time.process_time()
raw = fixture.read_bytes()
case = json.loads(gzip.decompress(raw))['61']
rows, cap = case['basis'], case['cap']
n = len(rows)
assert n == 60 and cap == 4363319
org = case['input_text'].encode()
assert sha(org)==case['sha256']
hnf = [ints(line) for line in org.decode().splitlines()[:n]]
index, root = hnf[0][0], -hnf[1][0] % hnf[0][0]
powers = [pow(root,j,index) for j in range(n)]
assert all(row==[index if i==0 else -powers[i]%index]+[int(i==j) for j in range(1,n)] for i,row in enumerate(hnf))
mat = fmpz_mat(rows)
assert abs(int(mat.det()))==index and not any(int(t)%index for t in (mat*fmpz_mat(n,1,powers)).entries())
assert all(len(row)==n for row in rows)
before_gram = time.process_time()
gram=(mat*mat.transpose()).tolist()
gram_text='['+';'.join(','.join(map(str,row)) for row in gram)+']'
gp=('G='+gram_text+';\ngettime();\n'+f'v=qfminim(G,{cap},,{flag});\n'
    +'print("MS ",gettime());\nprint("N ",v[1]);\nprint("MAX ",v[2]);\n'
    +'for(i=1,matsize(v[3])[2], print("V ",Vec(v[3][,i])));\nquit\n')
calc=time.process_time()
ver=subprocess.run(['gp','--version'],capture_output=True,text=True)
t0=clock();w0=time.monotonic()
r=subprocess.run(['gp','-fq','-s','256M'],input=gp,text=True,capture_output=True,preexec_fn=set_limit)
cpu=clock()-t0;wall=time.monotonic()-w0
t1=time.process_time()
coef=[ast.literal_eval(z[2:]) for z in r.stdout.splitlines() if z.startswith('V ')]
scores={}
for v in coef:
    assert len(v)==n and all(type(t) is int for t in v)
    w=tuple(sum(v[i]*rows[i][j] for i in range(n)) for j in range(n))
    q=sum(t*t for t in w)
    assert sum(i*j for i,j in zip(w,powers))%index==0 and 0<q<=cap
    assert w not in scores and tuple(-t for t in w) not in scores
    scores[w]=scores[tuple(-t for t in w)]=q
complete=r.returncode==0 and 'N ' in r.stdout and not r.stderr.strip()
if complete:
    N=int(next(z[2:] for z in r.stdout.splitlines() if z.startswith('N ')))
    assert N==len(scores)
    found=set(scores)=={tuple(case['word']),tuple(-t for t in case['word'])}
else: found=False
out=dict(flag=flag,cap=cap,original_hnf=case['sha256'],basis_sha256=sha(json.dumps(rows,separators=(',',':')).encode()),fixture_sha256=sha(raw),gram_sha256=sha(gram_text.encode()),max_abs_gram=max(abs(int(t)) for g in gram for t in g),valid_input_cpu=before_gram-start,gram_and_wire_cpu=calc-before_gram,external=ver.stdout+ver.stderr,child_cpu=cpu,wall=wall,returncode=r.returncode,stdout=r.stdout,stderr=r.stderr,completed=complete,agrees_with_proved_shell=found,physical_replay_cpu=time.process_time()-t1,physical_signed_grades=list(scores.values()),signed_word=min(scores) if scores else None)
(HERE/f'pari-{flag}.json').write_text(json.dumps(out,indent=2)+'\n')
print(flag,complete,found,cpu,wall,r.stdout[:100],r.stderr[:100],flush=True)
