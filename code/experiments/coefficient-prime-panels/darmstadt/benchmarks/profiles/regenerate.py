"""Rebuild a whole-ideal floor from an official HNF and compact certified geometry."""
import argparse
import json
import math
import os
import time
for var in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
from flint import fmpz_mat as Mat
from threadpoolctl import threadpool_limits
from geometry import geometry
from proposal import Hessian

def solve(n,B,geometry_only=False,max_frontier=3000000):
    start=time.process_time();data,N,bounds=geometry(n,B)
    K=data['K'];D=1<<25;d=n//2
    lower=np.array([z[0] for z in bounds],dtype=np.int64)
    upper=np.array([z[1] for z in bounds],dtype=np.int64)
    assert lower.shape==upper.shape==(d,d) and np.max(abs(lower))<2**40 and np.max(abs(upper))<2**40
    if geometry_only:return dict(rank=n,cap=B,geometry_checked=True,cpu=time.process_time()-start)
    rows=[list(map(int,s.split())) for s in data['input'].splitlines()]
    _,scale,hi,low,_,nc=rows[0];tar=(hi<<64)+low
    w,off,box=rows[1:4];A=rows[4:4+d];cuts=[[]for _ in range(d)]
    for k,l,h,*c in rows[4+d:4+d+nc]:cuts[k].append((l,h,c))
    caps=[min(tar,(v<<64)+l)for v,l in rows[4+d+nc:]]
    F=(lower.astype(float)+upper.astype(float)).T*(B/(2*K))
    threshold=math.log(B)-math.log(N)/d;target=(2*K*B*D)**d
    active=[((),0,np.zeros(0))];visited=excluded=0;stages=[];geom_cpu=time.process_time()-start
    for k in reversed(range(d)):
        candidates=[]
        for suffix,spent,prior in active:
            if spent>caps[k]:continue
            offset=off[k]-sum(a*b for a,b in zip(A[k][k+1:],suffix))
            r=math.isqrt((caps[k]-spent)//w[k])
            l=max(-box[k],-((r-offset)//scale));h=min(box[k],(r+offset)//scale)
            for m,M,c in cuts[k]:
                v=sum(a*b for a,b in zip(c[1:],suffix))
                l=max(l,-((v-m)//c[0]));h=min(h,(M-v)//c[0])
            candidates.extend(((y,)+suffix,spent+w[k]*(scale*y-offset)**2,prior)for y in range(l,h+1))
            if len(candidates)>max_frontier:
                raise RuntimeError(f"Frontier guard at level {k}, no certificate reported")
        zc=len(candidates);visited+=zc
        if not zc:
            stages.append((k,0,0));active=[];break
        if not k:
            raise RuntimeError(f'{zc} unresolved complete profiles survived, no floor certified')
        engine=Hessian(F[:,k:],B,N)
        # An additional margin improves the chance of a strict rational certificate.
        engine.threshold+=.005
        lohi=Mat((lower[k:]+upper[k:]).tolist());err=(upper[k:]-lower[k:]).max(axis=1)
        active=[]
        for j in range(0,zc,256):
            batch=candidates[j:j+256];Z=np.array([row[0]for row in batch],dtype=np.int64)
            warm=np.zeros_like(Z,float)
            if warm.shape[1]>1:warm[:,1:]=np.array([row[2]for row in batch])
            lam,scores=engine.solve(Z,warm,6)
            use=np.flatnonzero(scores>threshold+1e-8)
            keep=np.ones(len(batch),bool)
            if len(use):
                C=np.rint(lam[use]*D)
                assert np.isfinite(C).all() and np.max(np.abs(C))<2**51
                C=C.astype(np.int64)
                mag=max(sum(abs(int(t)) for t in row)for row in C)
                assert max(box[k:])*mag<2**61 and max(map(int,err))*mag<2**61
                delt=D-np.einsum('ij,ij->i',C,Z[use])
                for i in np.flatnonzero(delt<0):
                    ix=int(np.argmax(abs(Z[use[i]])));zz=int(Z[use[i],ix])
                    a=(-int(delt[i])+abs(zz)-1)//abs(zz)
                    C[i,ix]-=a if zz>0 else -a;delt[i]+=a*abs(zz)
                # Calculate the error bound after the coordinate repair.
                mag=max(sum(abs(int(t))for t in row)for row in C)
                assert max(box[k:])*mag<2**61 and max(map(int,err))*mag<2**61
                assert np.array_equal(delt,D-np.einsum('ij,ij->i',C,Z[use]))
                error=np.abs(C)@err
                for i,delta,e,z in zip(use,delt,error,(Mat(C.tolist())*lohi).tolist()):
                    assert delta>=0
                    base=2*K*int(delta)-B*int(e)
                    qs=[base+B*int(t)for t in z]
                    if min(qs)>0 and N*math.prod(qs)>target:keep[i]=False
            active.extend((s,e,lam[i].copy())for i,(s,e,_)in enumerate(batch)if keep[i])
        stages.append((k,zc,len(active)));excluded+=zc-len(active)
        if k%8==0: print(f'rank {n}, level {k}, visited {zc}, kept {len(active)}',flush=True)
        if not active:break
    if active:raise RuntimeError('Certificate incomplete.')
    return dict(rank=n,cap=B,original_lower=B+1,epoch_cpu=time.process_time()-start,geometry_cpu=geom_cpu,
                source_hnf=data['official'],visited=visited,strict_exclusions=excluded,stages=stages)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    ap=argparse.ArgumentParser();ap.add_argument('n',type=int);ap.add_argument('B',type=int)
    ap.add_argument('--geometry-only',action='store_true');ap.add_argument('--json')
    ap.add_argument('--max-frontier',type=int,default=3000000)
    a=ap.parse_args()
    with threadpool_limits(limits=1):result=solve(a.n,a.B,a.geometry_only,a.max_frontier)
    output=json.dumps(result,indent=2)+'\n'
    if a.json:
        from pathlib import Path
        Path(a.json).write_text(output)
    else:print(output)
