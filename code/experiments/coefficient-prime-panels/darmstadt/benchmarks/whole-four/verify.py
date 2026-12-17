"""Replay the four packing ceilings and the final, conditional lower-bound transfers."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import time
import importlib.util

from flint import arb, ctx, fmpq
from rational import logarithm, root_bounds

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def upper(n, rows, public, angular, volume):
    cert = json.loads((public / f'certificate-{n}.json').read_bytes())
    r = rows[0]['uppers']
    Q = fmpq
    s = Q(cert['s'])
    H, H0 = Q(r['H']), Q(cert['H'])
    l, p = 2, n//4
    assert H == s+Q(r['tick'],r['scale']) and H0<H<Q(1,2)
    assert 2*l*p == n and (2*(1-H))**p >= 2
    g,factor,f = angular.polynomial(n,cert,list(map(Q,cert['weights'])))
    assert len(angular.signs(n,g,factor,f,H0,cert)) == f.degree()+1
    assert len(cert['root_boxes']) == f.degree()
    shifted = f(angular.Poly([H0,1]))
    assert shifted[0]>0 and min(shifted.coeffs())>=0
    ctx.prec=352
    for panels,order in [(128,24),(256,32),(512,40),(1024,48)]:
        signed=volume.angular(n,p,Q(l),H,s,cert['root_boxes'],panels,order)
        if signed<0:
            break
    else:
        raise ArithmeticError('The interval sign was not separated')

    def moment(t):
        t=arb(t)
        return 2*(t.exp()-1-t)/t**2

    result=[]
    for row in rows:
        s0=row['seed']
        c=cert['cases'][s0]
        assert c['original']==row['hnf'] and c['P']==row['P'] and c['root']==row['root']
        P=angular.official_digest(n,s0,c)
        assert int(c['P'],16)==P
        mass=arb(math.factorial(n//2)*P)*arb(Q(cert['harmonic_ratio']))*moment(2*l)/moment(l)**2
        bound=2*(1-arb(H))*mass.root(n//2)/arb.pi()
        q=bound.floor().unique_fmpz()
        assert q is not None and q < bound < q+1 and int(q)==row['uppers']['cutoff']
        result.append(int(q))
    return result


def lower(row):
    n,seed=row['n'],row['seed']
    m,g,anchor=row['m'],row['g'],row['anchor']
    d=m*g
    P=int(row['P'],16)
    C=row['odd_cofactor']
    assert n==2*d
    path=HERE/'inverse'/row['frame']
    assert sha(path)==row['frame_sha']
    inv=json.loads(gzip.decompress(path.read_bytes()))
    assert inv['hnf']==row['hnf']
    if 'P' in inv:
        assert int(inv['P'],16)==P
    den=inv['den']*inv['B']**g
    panel=sorted(range(m), key=lambda i:(max(abs(y) for r in (inv['lo'][i],inv['hi'][i]) for y in r),i))[:16]
    assert panel==row['panel']

    def form(terms):
        lo,hi=[0]*m,[0]*m
        for i,k in terms:
            for j,(a,b) in enumerate(zip(inv['lo'][i],inv['hi'][i])):
                lo[j]+=min(k*a,k*b)
                hi[j]+=max(k*a,k*b)
        return anchor**g*sum(lo),anchor**g*sum(hi),min(min(lo),0),max(max(hi),0)

    axes=[form([(i,1)]) for i in range(m)]
    normals=[(1,0),(0,1),(1,-1),(1,1),(1,-2),(1,2),(2,-1),(2,1)]
    pairs=[[form([(i,u),(j,v)]) for u,v in normals] for i,j in combinations(panel,2)]

    @lru_cache(None)
    def exceptions(step):
        if step==0:
            return True
        D=(anchor+m*step)**g-anchor**g

        def interval(t):
            a,b,l,h=t
            return -((-(a+l*D))//den),(b+h*D)//den

        if any(l>h for l,h in map(interval,axes)):
            return True
        for pair in pairs:
            bands=list(map(interval,pair))
            (a,b),(c,e)=bands[:2]
            if b-a>=512:
                continue
            ok=any(all(l<=p*x+q*y<=h for (p,q),(l,h) in zip(normals[2:],bands[2:]))
                   for y in range(e,c-1,-1) for x in range(a,b+1))
            if not ok:
                return True
        return False

    def transfer(cofactor,step):
        B=anchor+step
        _, loghi=logarithm(F(anchor**d,P*cofactor))
        for theta,extra in zip([F(0),F(1,32),F(1,8)], row['old_contrast']):
            upper_values=[]
            for beta in (2,3,4,8,16):
                mult=((beta**2-1)**(m//8)*beta**(3*m//4))**g
                lo,_=root_bounds(P*cofactor*mult,d,anchor)
                upper_values.append(loghi+d*(F(5*step,4*anchor)+theta*(F(beta*B,anchor)-lo)))
            if min(upper_values)>F(row['old_energy']+extra,2**24):
                return False
        for l,r,lo,hi,_ in row['rank_bins']:
            for high,j,tick in ((True,l,hi),(False,m-r+1,lo)):
                x=F(anchor*tick,2048)
                if high and j==m:
                    continue
                if (high and x<B) or (not high and x>B):
                    return False
                upper=0
                if j==m:
                    upper=x**d
                elif m*B>j*x:
                    upper=(x**j*((m*B-j*x)/(m-j))**(m-j))**g
                if upper>P*cofactor:
                    return False
        return exceptions(step)

    assert transfer(C,row['ordinary_step']) and transfer(2*C,row['even_step'])
    even=anchor+row['even_step']+1
    odd=anchor+row['ordinary_step']+1
    even+=even%2
    odd+=1-odd%2
    assert (even,odd,min(even,odd))==(row['even_floor'],row['odd_floor'],row['whole'])
    return min(even,odd)


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('cumulative_packing',nargs='?',type=Path,default=HERE.parent/'cumulative-packing')
    args=cli.parse_args()
    doc=json.loads((HERE/'inputs.json').read_bytes())
    for name,sha0 in doc['public_sha256'].items():
        assert sha(args.cumulative_packing/name)==sha0
    angular=load_module('verify',args.cumulative_packing/'verify.py')
    volume=load_module('published_radial',args.cumulative_packing/'volume_radial.py')
    out=[]
    for n in (512,1024):
        cases=[r for r in doc['cases'] if r['n']==n]
        before=time.process_time()
        hi=upper(n,cases,args.cumulative_packing,angular,volume)
        midpoint=time.process_time()
        lo=[lower(r) for r in cases]
        out.append(dict(rank=n,seed0=[lo[0],hi[0]],seed1=[lo[1],hi[1]],upper_cpu=midpoint-before,
                        transfer_cpu=time.process_time()-midpoint))
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
