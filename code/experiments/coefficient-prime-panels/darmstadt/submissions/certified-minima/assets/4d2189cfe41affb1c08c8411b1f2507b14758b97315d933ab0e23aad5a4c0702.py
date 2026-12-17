"""HNF-only closed coefficient-ball trial on authentic non-dyadic Darmstadt ideals."""
import hashlib, json, re, subprocess, sys, time, zipfile
from pathlib import Path
from flint import fmpz_mat
here=Path(__file__).resolve().parent
old=here.parents[1]/'closure-targets-20261214/darmstadt-controls'
sys.path.insert(0,str(old))
from verify import descriptor
d,m=map(int,sys.argv[1:])
stem=f'{d}-{m}'
read=lambda l:list(map(int,re.findall(rb'-?\d+',l)))
dump=lambda a:('['+'\n'.join('['+' '.join(map(str,row))+']' for row in a)+']\n').encode()
load=lambda b:[read(l) for l in b.splitlines() if read(l)]
sha=lambda b:hashlib.sha256(b).hexdigest()
assert __debug__;begin=time.monotonic()
archive=here/f'rank{d}.zip'; fn=f'ideallatticedim{d}index{m}seed0.txt'; raw=zipfile.ZipFile(archive).read(fn) if archive.exists() else (here/f'generated-{d}-{m}.txt').read_bytes()
lines=raw.splitlines(); O=[read(l) for l in lines[:d]]; P=O[0][0];r=-O[1][0]%P
X=[pow(r,i,P) for i in range(d)];phi=read(lines[-1])
assert len(lines)==d+3 and read(lines[-2])==[d,m,0] and len(phi)==d+1 and phi[-1]==1
assert sum(a*pow(r,i,P) for i,a in enumerate(phi))%P==0
member=lambda w:len(w)==d and sum(a*b for a,b in zip(w,X))%P==0
assert all(len(row)==d and all(row[j]==int(j==i) for j in range(1,d)) and member(row) for i,row in enumerate(O))
wtime={}
def run(name,cmd,inp,timeout):
    t=time.monotonic()
    ans=subprocess.run(cmd,input=inp,capture_output=True,timeout=timeout)
    assert ans.returncode == 0 or (name=="bkz" and ans.returncode==8), (name,ans.returncode,ans.stderr)
    wtime[name]=time.monotonic()-t
    return ans
F='/private/tmp/hooiwagen-darmstadt-256-512/flatter-src/build-clang/bin/flatter'
red=run('flatter',[F],dump(O),120).stdout
data=run('bkz',['fplll','-a','bkz','-b','28','-bkzmaxloops','2'],red,120).stdout
rows=load(data);C=fmpz_mat(rows);assert C.nrows()==C.ncols()==d and abs(C.det())==P and all(member(w) for w in rows)
(here/f'basis-{stem}.txt').write_bytes(data)
# The cap is acquired from the independently verified full input basis.
word=min(rows,key=lambda x:sum(y*y for y in x));assert member(word) and any(word)
cap=sum(x*x for x in word)
t=time.monotonic();scale,ww,A,den=descriptor(C*C.transpose());wtime['exact-lower-form']=time.monotonic()-t
sys.path.insert(0,'/Users/sasha/hooiwagen-publish-20261207/code/experiments/coefficient-prime-panels/darmstadt')
from public_forms import verify_small_search_range
verify_small_search_range(cap,scale,ww,A)
inp='\n'.join([f'{d} {scale} {cap} 1600000000',' '.join(map(str,ww))]+[' '.join(map(str,row[i:])) for i,row in enumerate(A)])+'\n'
res=run('integer-closed',[str(old/'enumerate')],inp.encode(),150)
nodes,leaves=read(res.stderr);cl=load(res.stdout);assert len(cl)==leaves
vs=[];allwords=[]
for c in cl:
 w=list(map(int,(fmpz_mat([c])*C).tolist()[0]));assert member(w)
 q=sum(x*x for x in w)
 if 0<q<=cap:allwords.extend([tuple(w),tuple(-x for x in w)])
assert len(set(allwords))==len(allwords) and tuple(word) in allwords
minq=min(sum(x*x for x in w) for w in allwords);vs=sorted(w for w in allwords if sum(x*x for x in w)==minq)
receipt=dict(rank=d,conductor=m,seed=0,url=(f'https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim{d}.zip' if archive.exists() else 'https://www.latticechallenge.org/ideallattice-challenge/generator.php'),generator_post=None if archive.exists() else {'dimension':m,'seed':0,'sent':'true'},archive=sha(archive.read_bytes()) if archive.exists() else None,member=fn if archive.exists() else None,original=sha(raw),binary_sha256=sha((old/'enumerate').read_bytes()),enumerator_sha256=sha((old/'enumerate.cpp').read_bytes()),verifier_sha256=sha((old/'verify.py').read_bytes()),reduced_basis_sha256=sha(data),index=str(P),cap=cap,minimum=minq,one=vs[0],signed=len(vs),all_sha256=sha(json.dumps(vs,separators=(',',':')).encode()),nodes=nodes,leaves=leaves,times=wtime,total_elapsed=time.monotonic()-begin)
(here/f'control-{stem}.json').write_text(json.dumps(receipt,indent=2)+'\n');print(stem,minq,len(vs),nodes,wtime,flush=True)
