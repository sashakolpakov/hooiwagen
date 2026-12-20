"""Tighten the rank48 tariff using exact suffix charges before opening a cursor."""
from hashlib import sha256
from math import isqrt
from time import monotonic,process_time
import json,os,sys
from flint import fmpz_mat
from preflight import D,O,F,C,WORKER,read,save,sha,rows,shape
from tariff_core import tables,SATURATION
from price_affine import cursor

def boundaries(g,path,rem,signed):
    i,shift,center=g.center(path)
    radius=isqrt(rem//g.weights[i])
    ll=-((radius+shift)//g.scale)
    rr=(radius-shift)//g.scale
    if not signed:ll=max(0,ll)
    for x in range(ll,rr+1):
        need=(g.scale*x+shift)**2*g.weights[i]
        yield (path+(x,),rem-need,signed or x!=0)
def main():
    assert os.getpriority(os.PRIO_PROCESS,0)==19
    started,wall=process_time(),monotonic()
    plan=read(D/'plan.json')
    row,=(r for r in plan['bounded_cases']if r['name']=='48-144-0')
    assert not row['descriptors_present']
    cap=row['known_attained']['q']
    src=O/row['chosen']['path']
    A=fmpz_mat(rows(src.read_bytes()))
    assert sha(src.read_bytes())==row['chosen']['basis_sha']
    g=shape(A,cap)
    assert g.digest()==row['geometry']
    # The recurrence deterministically upper-bounds all integer continuations in each energy bin.
    t=tables(g.weights,cap,128,64)
    qu=64*g.scale**2
    frontier=[((),cap*g.scale**2,False)]
    prefix=0
    res=[]
    for step in range(9):
        count=prefix
        left=48-step
        for path,Rr,signed in frontier:
            a=int(t[left][Rr//qu])
            if not signed:a=(a+left+1)//2
            count+=a
        res.append(dict(depth=step,prefix_visits=prefix,size=len(frontier),integer_upper=count))
        print(step,len(frontier),count,flush=True)
        if count<=3300000000 or len(frontier)>100000 or step>=8:break
        prefix+=len(frontier)
        frontier=[p for a,b,c in frontier for p in boundaries(g,a,b,c)]
    best=min(res,key=lambda v:(v['integer_upper'],v['depth']))
    out=dict(fixture=row['fixture'],hnf=row['hnf_sha'],source_plan_sha=sha((D/'plan.json').read_bytes()),
        cap=cap,frame_sha=row['chosen']['basis_sha'],geometry=g.digest(),tightened=best,curve=res,
        new_bound=best['integer_upper'],gate=best['integer_upper']+2<=3300000000,
        bins=128,quantum=64,cpu=process_time()-started,wall=monotonic()-wall)
    if out['gate']:
        dest=D/'ready'/row['name']
        dest.mkdir(exist_ok=False)
        (dest/'frame.basis').write_bytes(src.read_bytes())
        payload=g.wire(best['integer_upper']+2)
        c0=(cursor(())+cursor(None)).encode()
        (dest/'bounds.txt').write_bytes(payload)
        (dest/'cursor.txt').write_bytes(c0)
        out['job']=dict(**{k:v for k,v in row.items()if k not in ('node_allowance','descriptors_present')},
                        node_allowance=best['integer_upper']+2,descriptor_sha=sha(payload),cursor_sha=sha(c0),
                        descriptors_present=True)
    save(D/'48-tariff.json',out)
    print('terminal',out['new_bound'],out['gate'],out['cpu'],flush=True)
if __name__=='__main__':main()
