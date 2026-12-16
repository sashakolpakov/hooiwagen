"""Call the installed fplll library's exact evaluator at a supplied closed cap."""
from fractions import Fraction as F
import gzip
import hashlib
import json
from pathlib import Path
import re
import resource
import shlex
import subprocess
import sys
import tempfile
import time
from flint import fmpz_mat

d=Path(__file__).resolve().parent
fixture = Path(sys.argv[1]) if len(sys.argv)>1 else d.parent/'cases.json.gz'
def set_limit():resource.setrlimit(resource.RLIMIT_CPU,(120,121))
def child_cpu():
 u=resource.getrusage(resource.RUSAGE_CHILDREN)
 return u.ru_utime+u.ru_stime
clock=time.process_time()
case=json.loads(gzip.decompress(fixture.read_bytes()))['61'];rows=case['basis'];n=len(rows);cap=case['cap']
assert n==60 and cap==4363319
G=fmpz_mat(rows); gram=(G*G.transpose()).tolist(); g=[list(map(int,r)) for r in gram]
# Verify fplll's reduced-input precondition by exact fraction-free LDL.
prev=1; old_pivot=None; largest_mu=F(0); least_lovasz=None
for i in range(n):
 diag=g[i][i]; p=F(diag,prev); assert p>0
 if i:
  lv=p/old_pivot+old_mu**2;least_lovasz=lv if least_lovasz is None else min(lv,least_lovasz)
  assert lv>=F(99,100)
 for j in range(i+1,n):
  mu=F(g[j][i],diag);largest_mu=max(largest_mu,abs(mu));assert abs(mu)<=F(51,100)
 old_mu=F(g[i+1][i],diag) if i+1<n else F(0)
 for j in range(i+1,n):
  for k in range(i+1,n):
   v=g[j][k]*diag-g[j][i]*g[i][k];g[j][k],r=divmod(v,prev);assert r==0
 prev=diag;old_pivot=p
assert hashlib.sha256(case['input_text'].encode()).hexdigest()==case['sha256']
h=[list(map(int,re.findall(r'-?\d+',l))) for l in case['input_text'].splitlines()[:n]]
P=h[0][0];root=-h[1][0]%P;pw=[pow(root,i,P) for i in range(n)]
assert all(row==[P if i==0 else -pw[i]%P]+[int(i==j) for j in range(1,n)] for i,row in enumerate(h))
assert int(abs(G.det()))==P and not any(int(v)%P for v in (G*fmpz_mat(n,1,pw)).entries())
wire='['+'\n'.join('['+' '.join(map(str,r))+']' for r in rows)+f']\n{cap}\n'
setup=time.process_time()-clock
with tempfile.TemporaryDirectory() as t:
 bin=Path(t)/'enum';flags=shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','fplll','mpfr','gmp'],text=True))
 t0=child_cpu()
 subprocess.run(['c++','-std=c++17','-O3',str(d/'external.cpp'),'-o',bin,*flags],check=True)
 compile_cpu=child_cpu()-t0
 t0=child_cpu();w0=time.monotonic()
 res=subprocess.run([bin],input=wire,text=True,capture_output=True,preexec_fn=set_limit)
 child=child_cpu()-t0;wall=time.monotonic()-w0
t0=time.process_time()
signed=set();coeff=[]
for line in res.stdout.splitlines():
 if line.startswith('['):
  v=[F(t) for t in line.strip('[]').split()];assert all(t.denominator==1 for t in v) and len(v)==n
  v=list(map(int,v));coeff.append(v);w=tuple(sum(v[i]*rows[i][j] for i in range(n)) for j in range(n))
  assert w not in signed and tuple(-a for a in w) not in signed
  assert sum(i*j for i,j in zip(pw,w))%P==0 and 0<sum(a*a for a in w)<=cap
  signed.update((w,tuple(-a for a in w)))
complete=res.returncode==0
agrees=complete and signed=={tuple(case['word']),tuple(-a for a in case['word'])}
ans=dict(software='fplll '+subprocess.check_output(['pkg-config','--modversion','fplll'],text=True).strip(),cap=cap,original_hnf=case['sha256'],basis_sha256=hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest(),compile_cpu=compile_cpu,setup_cpu=setup,solver_process_cpu=child,solver_wall=wall,returncode=res.returncode,completed=complete,agrees_with_proved_shell=agrees,stderr=res.stderr,stdout=res.stdout,coefficients=coeff,signed_word=min(signed) if signed else None,signed_count=len(signed),physical_replay_cpu=time.process_time()-t0,largest_abs_mu=str(largest_mu),least_lovasz=str(least_lovasz))
(d/'fplll.json').write_text(json.dumps(ans,indent=2)+'\n')
print(res.returncode,child,wall,agrees,res.stderr,flush=True)
