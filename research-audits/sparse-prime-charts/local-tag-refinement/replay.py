"""Exact local residues in Q[X]/(X^n+1). Writes nothing; stdout is JSON."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

from flint import fmpq_poly, fmpz_poly

HERE = Path(__file__).resolve().parent


class DyadicField:
    def __init__(self, n):
        self.n = n
        self.modulus = fmpq_poly([1] + [0]*(n-1) + [1])
        self.x = fmpq_poly([0, 1])
        self.one = fmpq_poly([1])
        self.pi = self.one-self.x
        self.pi_inverse = fmpq_poly([1]*n)/2
        assert self.mul(self.pi, self.pi_inverse) == self.one
        self.taylor = [[(-1)**j*comb(i,j) if i >= j else 0
                        for i in range(n)] for j in range(n)]

    def mul(self, a, b):
        return (a*b) % self.modulus

    def div(self, a, b):
        gcd, inv, _ = b.xgcd(self.modulus)
        assert gcd == self.one
        z = self.mul(a, inv)
        assert self.mul(z,b) == a
        return z

    def bar(self, a):
        return fmpq_poly([a[0]]+[-a[j] for j in range(self.n-1,0,-1)])

    def tau(self, a):
        return fmpq_poly([a[j]*(-1)**j for j in range(self.n)])

    def valuation(self, a):
        if not a:
            raise ValueError('valuation of zero')
        # Expansion in pi=1-X. Distinct degrees below n have distinct
        # valuations mod n, so the least valued nonzero term never cancels.
        co = [a[j] for j in range(self.n)]
        def v2(z):
            return (abs(z) & -abs(z)).bit_length()-1
        grades = []
        for j,row in enumerate(self.taylor):
            t = sum(x*y for x,y in zip(co,row))
            if t:
                grades.append(j+self.n*(v2(int(t.numerator))-v2(int(t.denominator))))
        return min(grades)

    def digits(self, a, levels):
        # Independent local reduction by successive F2 digits. A globally
        # fractional element integral at 2 has odd power-basis denominator.
        residue = 0
        for k in range(levels):
            assert int(a.denom())%2 == 1
            bit = sum(int(x) for x in a.numer().coeffs()) % 2
            residue |= bit << k
            a = self.mul(a-bit,self.pi_inverse)
        return residue

    def mod_two_power(self, a, k):
        q = 1 << k
        inv = pow(int(a.denom()),-1,q)
        return tuple(int(a.numer()[j])*inv%q for j in range(self.n))

    def norm(self, a):
        return self.modulus.resultant(a)


def check(n, depth):
    K=DyadicField(n)
    one,x=K.one,K.x
    t=x-K.bar(x)
    lam=-K.mul(t,t)
    assert K.bar(lam)==K.tau(lam)==lam and K.valuation(lam)==4 and K.valuation(t)==2
    f=one+x-K.mul(x,x)
    herm=K.mul(f,K.bar(f))
    assert herm==one+lam and K.tau(herm)==herm
    base_tag=K.div(f,K.tau(f))
    f_norm=K.norm(f)
    levels=max(3*n,n+4*depth+4)
    powers=[one]
    for _ in range(depth):powers.append(K.mul(powers[-1],lam))
    roots=[one]
    for _ in range(1,2*n):roots.append(K.mul(roots[-1],x))
    ci=[]; vi=[]; tags=[]; tag_digits=[]; root_digits=[]; vals=Counter(); norms=set()
    for mask in range(1<<depth):
        c=sum((p for i,p in enumerate(powers[1:]) if mask & (1<<i)), fmpq_poly([]))
        assert K.tau(c)==K.bar(c)==c
        w=one+K.mul(c,x)
        u=K.div(w,K.bar(w))
        v=K.div(u,K.tau(u))
        h=K.div(c,one-K.mul(c,c))
        assert v==K.div(one+K.mul(t,h),one-K.mul(t,h))
        assert K.mul(u,K.bar(u))==one and K.mul(v,K.tau(v))==one
        assert K.mul(v,K.bar(v))==one and K.norm(u)==K.norm(v)==1
        z=K.mul(u,f)
        tag=K.div(z,K.tau(z))
        assert tag==K.mul(base_tag,v) and K.valuation(base_tag)==0
        assert K.mul(z,K.bar(z))==herm and K.norm(z)==f_norm
        assert K.mul(tag,K.tau(tag))==one and K.mul(tag,K.bar(tag))==one and K.norm(tag)==1
        norms.add(str(K.norm(z)))
        ci.append(c);vi.append(v);tags.append(tag)
        tag_digits.append(K.digits(tag,levels))
        root_digits.append([K.digits(K.mul(tag,mu),levels) for mu in roots])
    for i,j in combinations(range(1<<depth),2):
        first=((i^j)&-(i^j)).bit_length()   # first differing lambda power, starting at 1
        cv=K.valuation(ci[i]-ci[j]); actual=K.valuation(vi[i]-vi[j])
        assert cv==4*first and actual==n+2+cv and K.valuation(tags[i]-tags[j])==actual
        delta=tag_digits[i]^tag_digits[j]
        assert delta and (delta & -delta).bit_length()-1==actual
        vals[actual]+=1
    counts=[]
    for k in range(levels+1):
        modulus_mask=(1<<k)-1
        seen=len({v & modulus_mask for v in tag_digits})
        roots_seen=len({min(t & modulus_mask for t in orbit) for orbit in root_digits})
        expect=2**sum(n+2+4*j<k for j in range(1,depth+1))
        assert seen==expect==roots_seen
        counts.append(seen)
    rational_moduli={}
    for k in (1,2,3):
        size=len({K.mod_two_power(tag,k) for tag in tags})
        assert size==counts[k*n]
        rational_moduli[str(1<<k)]=size
    return dict(n=n,degree_H=n//4,representatives=len(tags),pairs=sum(vals.values()),
                norm_of_all_z=sorted(norms),pair_valuation_histogram=dict(sorted(vals.items())),
                precision_pi_exponents=list(range(levels+1)),distinct_tags=counts,
                distinct_mod_all_roots_equals_raw=True, rational_modulus_distinct_counts=rational_moduli,
                assertions='all passed')


if __name__=='__main__':
    protocol_bytes=(HERE/'protocol.json').read_bytes()
    meta=json.loads(protocol_bytes)
    assert sha256(Path(__file__).read_bytes()).hexdigest()==meta['source_sha256']
    results=[check(n,meta['depth']) for n in meta['degrees']]
    print(json.dumps({'protocol_sha256':sha256(protocol_bytes).hexdigest(),'degrees':results},indent=2))
