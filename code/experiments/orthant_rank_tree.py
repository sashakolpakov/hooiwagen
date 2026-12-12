"""Discover a physical partition tree using only computed binary residue ranks."""

from math import isqrt
import numpy as np
import orthant_residue_cores as ort
from orthant_binary_support import at, intersection_witness


def singleton(r, bits):
    return [tuple(np.array([[int(b == (r>>j)&1)]],dtype=np.int64) for b in (0,1))
            for j in range(bits)]


def circular_convolution(a,b,p):
    if a is None or b is None:
        return None
    answers=[]
    for wrap in (0,1):
        cores=[]
        for j,(mat_a,mat_b) in enumerate(zip(a,b)):
            start=[0] if j == 0 else [-1,0,1]
            end=[0] if j+1 == len(a) else [-1,0,1]
            rows=mat_a[0].shape[0]*mat_b[0].shape[0]
            cols=mat_a[0].shape[1]*mat_b[0].shape[1]
            pair=[]
            for r in (0,1):
                mat=np.zeros((len(start)*rows,len(end)*cols),dtype=np.int64)
                for x in (0,1):
                    for y in (0,1):
                        block=np.kron(mat_a[x],mat_b[y])
                        for si,carry in enumerate(start):
                            u=carry+x+y-r-wrap*((p>>j)&1)
                            if u%2==0 and u//2 in end:
                                off=end.index(u//2)*cols
                                mat[si*rows:(si+1)*rows,off:off+cols] ^= block
                pair.append(mat)
            cores.append(tuple(pair))
        answers.append(cores)
    return ort.minimize(ort.restrict_prime(ort.add(answers),p))


def difference_read(h,t,p):
    if h is None:
        return None
    m=len(h)
    flipped=[(b,a) for a,b in ort.integer_read(h,p-(1<<m)+1)]
    zero=singleton(0,m) if at(h,0) else None
    neg=ort.minimize(ort.restrict_prime(ort.add([flipped,zero]),p))
    return ort.shifted(neg,-t,p)


def run():
    ort.FIELD=2
    n,p,w,scale,cap,rank_cap=8,17,3,9,3,3
    weights=[scale*pow(w,i,p)%p for i in range(1,n)]
    emax=(cap-1)//2
    try:
        ort.compile_inputs(weights,p,emax,rank_cap)
    except ort.RankLimit as overflow:
        print(f"sequential rejected at {overflow}")
    else:
        raise AssertionError("sequential control should overflow")
    accepted={}
    trials=overflow_count=0
    for length in range(1,len(weights)+1):
        for l in range(len(weights)+1-length):
            h=l+length
            split=None
            if length==1:
                hist=[singleton(isqrt(e)*weights[l]%p,p.bit_length()) if isqrt(e)**2==e
                      else None for e in range(emax+1)]
            else:
                split=next((s for s in range(l+1,h)
                            if (l,s) in accepted and (s,h) in accepted),None)
                if split is None:
                    continue
                left,right=accepted[l,split][0],accepted[split,h][0]
                hist=[ort.minimize(ort.add([circular_convolution(left[t],right[e-t],p)
                                            for t in range(e+1)])) for e in range(emax+1)]
                trials+=1
            peak=max((max(pair[0].shape[1] for pair in v) for v in hist if v is not None),default=0)
            if peak<=rank_cap:
                accepted[l,h]=hist,split
            else:
                overflow_count+=1

    def decode(l,h,e,t):
        hist,split=accepted[l,h]
        assert at(hist[e],t)
        if split is None:
            return [isqrt(e)]
        left=accepted[l,split][0]
        right=accepted[split,h][0]
        for u in range(e+1):
            r=intersection_witness(left[u],difference_read(right[e-u],t,p))
            if r is not None:
                return decode(l,split,u,r)+decode(split,h,e-u,(t-r)%p)
        raise AssertionError("nonzero node has no children")

    def shape(l,h):
        s=accepted[l,h][1]
        return str(l+1) if s is None else "("+shape(l,s)+","+shape(s,h)+")"

    root=accepted[0,n-1][0]
    for c in range(1,isqrt(cap)+1):
        for e in range(emax+1):
            for h in range(min(emax,cap-c*c-e)+1):
                delta=scale*c%p
                r=intersection_witness(root[e],ort.shifted(root[h],delta,p))
                if r is None:
                    continue
                x=decode(0,n-1,e,r)
                y=decode(0,n-1,h,(r+delta)%p)
                f=[c]+[a-b for a,b in zip(x,y)]
                assert sum(a*a for a in f)==3
                assert sum(a*pow(w,i,p) for i,a in enumerate(f))%p==0
                print(f"cap={rank_cap} convolution_calls_by_interval={trials} "
                      f"too_wide_intervals={overflow_count} accepted_intervals={len(accepted)} "
                      f"tree={shape(0,n-1)} residue={r} f={f}")
                return
    raise AssertionError("no physical hit")


if __name__=="__main__":
    run()
