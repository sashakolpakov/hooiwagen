"""Two wide compressed residue spectra prepare matched native words.

All trial sums use an exact ordinary-grade DP and independent wrap moments.
Only the separate original-word audit enumerates a physical box.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, isqrt

from flint import fmpq_mat, fmpz_mat
import sympy as sp

from conditional_residue_spectra import center, run as run_single


def shifts(moments, dx, dy, top):
    powers_x = [[comb(a,i)*dx**(a-i) for i in range(a+1)] for a in range(top+1)]
    powers_y = [[comb(b,j)*dy**(b-j) for j in range(b+1)] for b in range(top+1)]
    first = {(a,b):sum(c*moments[i,b] for i,c in enumerate(powers_x[a]))
             for a in range(top+1) for b in range(top+1-a)}
    return {(a,b):sum(c*first[a,j] for j,c in enumerate(powers_y[b]))
            for a in range(top+1) for b in range(top+1-a)}


@cache
def moments(rows, energy, top, prefix=()):
    empty = {(a,b):0 for a in range(top+1) for b in range(top+1-a)}
    if energy < 0:
        return empty
    if not rows:
        empty[0,0] = int(energy == 0)
        return empty
    digits = prefix[:1] if prefix else range(-isqrt(energy), isqrt(energy)+1)
    hx,hy = rows[0]
    for d in digits:
        child = moments(rows[1:],energy-d*d,top,prefix[1:])
        if child[0,0]:
            term = shifts(child,hx*d,hy*d,top)
            for key in empty:
                empty[key] += term[key]
    return empty


def cdiv(a, b):
    return -((-a)//b)


def spectral_cells(gram, compressed, radius, p):
    """Outward integer intervals around every eigenvalue, with exact enclosure tests."""
    op = fmpq_mat(gram).inv()*fmpq_mat(compressed)
    co = list(op.charpoly())
    x = sp.Symbol("x")
    poly = sp.Poly.from_list([sp.Rational(int(t.p),int(t.q)) for t in reversed(co)],x)
    out = []
    for (a,b),_ in poly.intervals(eps=sp.Rational(1,12)):
        lo=max(-p//2+1, int(sp.ceiling(a-radius)))
        hi=min(p//2, int(sp.floor(b+radius)))
        if lo<=hi:
            out.append((lo,hi))
    return out


def ratio(z):
    return Fraction(int(z.p),int(z.q))


class WideSpectrum:
    def __init__(self,row,prime,beta,energy,k,work):
        self.prime, self.beta, self.energy, self.k = prime,beta,energy,k
        self.rows=tuple((center(h,prime),center(beta*h,prime)) for h in row)
        self.work=work
        self.radius=min(Fraction(beta), Fraction(prime,beta+1))
        self.radius2=self.radius**2
        self.keys=[(i,b-i) for b in range(k+1) for i in range(b+1)]
        wraps=[]
        for side in range(2):
            high=isqrt(energy*sum(a[side]**2 for a in self.rows))
            bound=(high+prime//2)//prime
            wraps.append(range(-bound,bound+1))
        self.wraps=tuple(wraps)
        self.raw=self.read(())
        self.good={}
        if not self.raw[0,0]:
            return
        def mat(keys,x,y):
            return fmpz_mat([[self.raw[i+a+x,j+b+y] for a,b in keys] for i,j in keys])
        gram=mat(self.keys,0,0)
        rref,_,rank=gram.rref()
        independent=[self.keys[next(j for j in range(gram.ncols()) if rref[i,j])]
                     for i in range(rank)]
        gram=mat(independent,0,0)
        sx=spectral_cells(gram,mat(independent,1,0),self.radius,prime)
        sy=spectral_cells(gram,mat(independent,0,1),self.radius,prime)
        candidates=set()
        for (lx,hx),(ly,hy) in product(sx,sy):
            work["two-eigenvalue boxes"]+=1
            for nwrap in range(cdiv(beta*lx-hy,prime), (beta*hx-ly)//prime+1):
                work["cross-wrap branches"]+=1
                low=max(lx,cdiv(ly+prime*nwrap,beta))
                high=min(hx,(hy+prime*nwrap)//beta)
                for z in range(low,high+1):
                    assert ly<=center(beta*z,prime)<=hy
                    candidates.add(z)
        work["distinct physical label tests"]+=len(candidates)
        for z in sorted(candidates):
            coeff=self.witness(z)
            if coeff is not None:
                self.good[z]=coeff

    def read(self,prefix):
        top=2*self.k+2
        base=moments(self.rows,self.energy,top,prefix)
        shifts_x=[sum((-self.prime*w)**i for w in self.wraps[0]) for i in range(top+1)]
        shifts_y=[sum((-self.prime*w)**i for w in self.wraps[1]) for i in range(top+1)]
        mid={(a,b):sum(comb(a,i)*shifts_x[a-i]*base[i,b] for i in range(a+1))
             for a,b in base}
        return {(a,b):sum(comb(b,j)*shifts_y[b-j]*mid[a,j] for j in range(b+1))
                for a,b in mid}

    def guard(self,raw,z):
        m=shifts(raw,-z,-center(self.beta*z,self.prime),2*self.k+2)
        # The integer guard below has the same sign as its normalized version.
        numer,denom=self.radius2.numerator,self.radius2.denominator
        return {(i,j):numer*m[i,j]-denom*(m[i+2,j]+m[i,j+2])
                for i,j in m if i+j<=2*self.k}

    def witness(self,z):
        h=self.guard(self.raw,z)
        gram=fmpz_mat([[h[i+a,j+b] for a,b in self.keys] for i,j in self.keys])
        block=fmpz_mat([[gram[i,j] for j in range(1,len(self.keys))]
                        for i in range(1,len(self.keys))])
        rr,_,rank=block.rref()
        pivots=[1+next(j for j in range(block.ncols()) if rr[i,j]) for i in range(rank)]
        coeff=[Fraction(1)]+[Fraction(0)]*(len(self.keys)-1)
        if pivots:
            sol=fmpq_mat([[gram[i,j] for j in pivots] for i in pivots]).solve(
                fmpq_mat([[-gram[i,0]] for i in pivots]))
            for i,v in zip(pivots,sol):
                coeff[i]=ratio(v)
        if sum(int(gram[0,j])*c for j,c in enumerate(coeff))>0:
            return coeff
        return None

    def word(self,z):
        c=self.good[z]
        square=Counter()
        for (i,j),v in zip(self.keys,c):
            for (a,b),w in zip(self.keys,c):
                square[i+a,j+b]+=v*w
        prefix=()
        remaining=self.energy
        for _ in self.rows:
            for d in range(-isqrt(remaining),isqrt(remaining)+1):
                h=self.guard(self.read(prefix+(d,)),z)
                self.work["named signed prefix prices"]+=1
                if sum(h[key]*w for key,w in square.items())>0:
                    prefix+=(d,)
                    remaining-=d*d
                    break
            else:
                raise ArithmeticError("positive parent has no positive child")
        assert remaining==0
        assert center(sum(i*x for (i,_),x in zip(self.rows,prefix)),self.prime)==z
        return prefix


def run(n,p,root,cap,k):
    work=Counter()
    beta=isqrt(p)
    spectra={}
    for parity in range(2):
        row=[(-1)**parity*pow(root,i,p) for i in range(parity,n,2)]
        for b in range(cap+1):
            spectra[parity,b]=WideSpectrum(row,p,beta,b,k,work)
    accepted=[]
    for total in range(1,cap+1):
        for b in range(total+1):
            left,right=spectra[0,b],spectra[1,total-b]
            for z in sorted(left.good.keys()&right.good.keys()):
                x=tuple(c for xy in zip(left.word(z),right.word(z)) for c in xy)
                assert sum(c*c for c in x)==total
                assert sum(c*pow(root,i,p) for i,c in enumerate(x))%p==0
                recovered=(sum(c*c for c in x[::2]),
                           center(sum(c*pow(root,2*i,p) for i,c in enumerate(x[::2])),p))
                assert recovered==(b,z)
                accepted.append((b,z,x))
        if accepted:
            break
    if not accepted:
        print(f"n={n} p={p} k={k}: no joint signed shell")
        return []
    assert len({r[2] for r in accepted})==len(accepted)
    audit={x:sum(c*c for c in x) for x in product(range(-isqrt(total),isqrt(total)+1),repeat=n)
           if 0<sum(c*c for c in x)<=total and sum(c*pow(root,i,p) for i,c in enumerate(x))%p==0}
    assert total==min(audit.values()) and all(x in audit for _,_,x in accepted)
    print(f"n={n} prime={p} root={root} cap={cap} order={k}, beta={beta}, wide radius={spectra[0,0].radius}")
    print(f"first acquired shell {total}, normalized support {len(accepted)}, exact shell mass 1")
    print("labels",[(b,z) for b,z,_ in accepted],"physical sample",accepted[0][2])
    print("paid operations",dict(work),"independent shell",len(audit))
    return accepted


if __name__=="__main__":
    assert not run_single(4,17,2,14,2)
    assert len(run(4,17,2,14,2)) == 4
    assert not run(8,337,191,6,5)
