"""Finite exact matrix checks, with schedules supplied by construction."""
from collections import Counter
from pathlib import Path
import hashlib,io,json,math,signal,subprocess,sys,time
import numpy as np
from flint import nmod_mat
HERE=Path(__file__).resolve().parent;P=65537;L=48;RANK=2
CASES=[(d,seed) for d in (256,512) for seed in (None,2026120601,2026120602)]
TAG='two-pass-circuit-check-20261206'
def sha(b):return hashlib.sha256(b).hexdigest()
def put(path,x):
    b=x if isinstance(x,bytes) else (json.dumps(x,indent=2)+'\n').encode()
    with path.open('xb') as f:f.write(b)
def schedules(d,seed):
    if seed is None:return [(i,(i-1)%d,1) for i in range(d)],[(i,(i+1)%d,1) for i in range(d)]
    def make(lane):
        counter=0
        def draw(n):
            nonlocal counter
            while True:
                v=int.from_bytes(hashlib.sha256(f'{TAG}/{d}/{seed}/{lane}/{counter}'.encode()).digest(),'big');counter+=1
                if v<2**256-2**256%n:return v%n
        perm=list(range(d))
        for i in reversed(range(1,d)):
            j=draw(i+1);perm[i],perm[j]=perm[j],perm[i]
        # A long spine followed by a random recursive forest on the full prefix.
        rows=[]
        for k,i in enumerate(perm):
            j=perm[-1] if k==0 else perm[k-1 if k<3*d//4 else draw(k)]
            rows.append((i,j,1 if draw(2) else -1))
        return rows if lane==1 else list(reversed(rows))
    return make(1),make(2)
def mul(a,b):
    # Entries are integral. Reject any product that could overflow int64.
    assert a.shape[1]==b.shape[0] and a.shape[1]*int(abs(a).max(initial=0))*int(abs(b).max(initial=0))<2**62
    return a@b
def product(s,inv=False):
    d=len(s);A=np.eye(d,dtype=np.int64)
    for i,j,sign in (reversed(s) if inv else s):
        assert i!=j and sign in (-1,1) and len({p[0] for p in s})==d
        assert max(abs(A[:,i]).max(),abs(A[:,j]).max())<2**60
        A[:,i]+=(-sign if inv else sign)*A[:,j]
    return A
def cut(s,inv,actual):
    d=len(s);order=list(reversed(s)) if inv else s;depth={};parent={};weight={}
    for i,j,sign in order:
        parent[i]=j if j in depth else None
        depth[i]=1+depth[j] if j in depth else 0
        weight[i]=-sign if inv else sign
    residue=min(range(L),key=lambda r:(sum(h%L==r for h in depth.values()),r))
    ports=sorted(i for i,k in depth.items() if k%L==residue)
    pos={c:i for i,c in enumerate(ports)}
    Q=np.zeros_like(actual);B=np.zeros((len(ports),d),dtype=np.int64)
    for i,j,_ in order:
        if i in pos:B[pos[i],i]=1
        else:
            Q[i,i]=1
            if parent[i] is not None:
                Q[:,i]+=weight[i]*Q[:,j];B[:,i]=weight[i]*B[:,j]
            else:Q[j,i]+=weight[i]
    assert len(ports)<=d//L and np.all(np.sum(abs(B),axis=0)<=1)
    prefixmax=int(abs(Q).sum(axis=0).max());assert prefixmax<=L+1
    assert np.array_equal(actual,Q+mul(actual[:,ports],B))
    return Q,B,dict(ports=ports,residue=residue,maximum_depth=max(depth.values()),maximum_prefix_l1=prefixmax,
                    depth_residue_populations=[sum(h%L==r for h in depth.values()) for r in range(L)],
                    roots=sum(v is None for v in parent.values()))
def rank(m):return nmod_mat(m.tolist(),P).rank()
def run(d,seed):
    st=time.monotonic();n=d//RANK
    s1,s2=schedules(d,seed);A=product(s1);B=product(s2,True);S2=product(s2);I=np.eye(d,dtype=np.int64)
    assert np.array_equal(mul(S2,B),I) and np.array_equal(mul(B,S2),I)
    qa,ra,aa=cut(s1,False,A);qb,rb,bb=cut(s2,True,B)
    C=np.vstack((ra,rb));first={};relations=[];classes=Counter()
    for j in range(d):
        sites=np.flatnonzero(C[:,j])
        if not len(sites):
            relations.append(I[:,j]);classes['zero_column']+=1;continue
        sign=int(C[sites[0],j]);key=tuple((int(i),int(sign*C[i,j])) for i in sites)
        if key not in first:first[key]=(j,sign);continue
        k,old=first[key];relations.append(I[:,j]-sign*old*I[:,k]);classes['parallel_columns']+=1
    T=np.column_stack(relations);U=mul(A,T);V=mul(B,T)
    assert not np.any(mul(C,T)) and np.array_equal(U,mul(qa,T)) and np.array_equal(V,mul(qb,T))
    assert np.array_equal(mul(A,mul(S2,V)),U)
    norm=lambda M:np.sum(abs(M),axis=0)
    assert np.all(norm(U)<=(L+1)*norm(T)) and np.all(norm(V)<=(L+1)*norm(T))
    assert all(rank(X)==T.shape[1] for X in (T,U,V))
    assert T.shape[1]==d-len(first) and T.shape[1]>d-n
    a,b=ra.shape[0],rb.shape[0];maxsig=a+b+2*a*b
    assert len(first)<=maxsig and d-maxsig>d-n
    name=f'd{d}-'+('chain' if seed is None else str(seed));buf=io.BytesIO()
    np.savez_compressed(buf,A=A,B=B,QA=qa,QB=qb,RA=ra,RB=rb,T=T,U=U,V=V,portsA=aa['ports'],portsB=bb['ports'],S1_schedule=s1,S2_schedule=s2)
    out=buf.getvalue();put(HERE/(name+'.npz'),out)
    return dict(name=name,dimension=d,n=n,r=RANK,L=L,seed=seed,A_cut=aa,B_cut=bb,column_types=dict(classes),
        distinct_nonzero_signatures=len(first),upper_bound_distinct_nonzero_signatures=maxsig,relations=T.shape[1],
        prime_for_rank=P,rank_T=rank(T),rank_U=rank(U),rank_V=rank(V),required_strict_threshold=d-n,
        max_l1_t=int(norm(T).max()),max_l1_u=int(norm(U).max()),max_l1_v=int(norm(V).max()),
        cases_checked=d,relation_incidence_verified=True,coordinate_matching_verified=True,
        witness_sha256=sha(out),seconds=time.monotonic()-st)
def main():
    if sys.argv[1]=='case':
        d=int(sys.argv[2]);seed=None if sys.argv[3]=='None' else int(sys.argv[3])
        print(json.dumps(run(d,seed)),flush=True);return
    mf=dict(tag=TAG,cases=CASES,r=RANK,L=L,seconds=60,hashes={f:sha((HERE/f).read_bytes()) for f in ('check.py','PROTOCOL.md')})
    if sys.argv[1]=='freeze':put(HERE/'manifest.json',mf);print(sha((HERE/'manifest.json').read_bytes()));return
    assert sys.argv[1]=='run' and json.loads((HERE/'manifest.json').read_text())==json.loads(json.dumps(mf))
    rows=[]
    for d,s in CASES:
        st=time.monotonic()
        try:
            p=subprocess.run([sys.executable,'-B',__file__,'case',str(d),str(s)],capture_output=True,text=True,timeout=60)
            if p.returncode:raise RuntimeError(p.stderr)
            row={'status':'complete',**json.loads(p.stdout)}
        except Exception as e:row=dict(d=d,seed=s,status='timeout' if isinstance(e,subprocess.TimeoutExpired) else 'error',reason=repr(e))
        row['process_seconds']=time.monotonic()-st;rows.append(row)
        print(d,s,row['status'],row.get('rank_T'),row.get('reason'),flush=True)
    put(HERE/'results.json',rows)
if __name__=='__main__':main()
