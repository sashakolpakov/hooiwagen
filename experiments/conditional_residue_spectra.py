"""Prepare canonical compatible child words from independently acquired residue spectra.

The solver reads the prime, splitting root, cap and polynomial order. The final
enumerator checks the preparations and the minimum after all labels were selected.
"""
from functools import cache
from itertools import product
from math import comb, isqrt
from collections import Counter

import sympy as sp

X = sp.Symbol("X")
work = Counter()


def center(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


@cache
def shell_moments(row, energy, order, prefix=()):
    """Exact moments of the physical integer reading at one ordinary child grade."""
    if energy < 0:
        return (0,) * (order + 1)
    if not row:
        return (int(energy == 0),) + (0,) * order
    bound = isqrt(energy)
    digits = prefix[:1] if prefix else range(-bound, bound + 1)
    moments = [0] * (order + 1)
    for digit in digits:
        child = shell_moments(row[1:], energy - digit * digit, order, prefix[1:])
        if child[0]:
            shift = row[0] * digit
            for j in range(order + 1):
                moments[j] += sum(comb(j, i) * shift ** (j-i) * child[i] for i in range(j+1))
    return tuple(moments)


def wrap_moments(moments, modulus, wraps, label=0):
    order = len(moments) - 1
    shifts = [sum((-modulus*w-label)**i for w in wraps) for i in range(order+1)]
    return [sum(comb(j, i)*shifts[j-i]*moments[i] for i in range(j+1))
            for j in range(order+1)]


class Spectrum:
    def __init__(self, row, prime, energy, degree):
        self.row, self.prime, self.energy, self.degree = row, prime, energy, degree
        self.order = 2*degree+2
        high = isqrt(energy * sum(h*h for h in row))
        wrap_radius = (high+prime//2)//prime
        self.wraps = range(-wrap_radius, wrap_radius+1)
        self.raw = shell_moments(row, energy, self.order)
        self.witnesses = {}
        if not self.raw[0]:
            return
        m = wrap_moments(self.raw, prime, self.wraps)
        matrix = sp.Matrix(degree+1, degree+1, lambda i, j: m[i+j])
        _, pivots = matrix.rref()
        s = len(pivots)
        assert pivots == tuple(range(s))
        coeff = matrix[:s,:s].inv()*sp.Matrix(m[s:2*s])
        poly = sp.Poly(X**s-sum(c*X**j for j,c in enumerate(coeff)), X)
        candidates = set()
        for (lo, hi), _ in poly.intervals(eps=sp.Rational(1,4)):
            candidates.update(range(max(-prime//2+1, int(sp.floor(lo))-1),
                                    min(prime//2, int(sp.ceiling(hi))+1)+1))
        work["feature matrices"] += 1
        work["integer eigenvalue-neighborhood checks"] += len(candidates)
        for label in sorted(candidates):
            coeff = self.witness(label)
            if coeff is not None:
                self.witnesses[label] = coeff

    def witness(self, label):
        """Optimize the signed norm with constant coefficient pinned to one."""
        m = wrap_moments(self.raw, self.prime, self.wraps, label)
        n = self.degree+1
        G = sp.Matrix(n, n, lambda i,j: m[i+j]-m[i+j+2])
        B = G[1:,1:]
        _, pivots = B.rref()
        coeff = sp.zeros(n,1)
        coeff[0]=1
        if pivots:
            ix=[j+1 for j in pivots]
            u=G.extract(ix,ix).inv() * (-G.extract(ix,[0]))
            for j, v in zip(ix,u):
                coeff[j]=v
        assert all((G*coeff)[j] == 0 for j in range(1,n))
        if (G*coeff)[0] > 0:
            return list(coeff)
        return None

    def word(self, label):
        coeff = self.witnesses[label]
        def price(prefix):
            work["conditional prefix prices"] += 1
            mom = shell_moments(self.row,self.energy,self.order,prefix)
            m = wrap_moments(mom,self.prime,self.wraps,label)
            return sum(a*b*(m[i+j]-m[i+j+2]) for i,a in enumerate(coeff)
                                              for j,b in enumerate(coeff))
        prefix=()
        remaining=self.energy
        for _ in self.row:
            for z in range(-isqrt(remaining),isqrt(remaining)+1):
                if price(prefix+(z,))>0:
                    prefix += (z,)
                    remaining -= z*z
                    break
            else:
                raise ArithmeticError("positive signed parent lacks a positive child")
        assert remaining == 0
        assert center(sum(h*x for h,x in zip(self.row,prefix)),self.prime)==label
        return prefix


def run(n, prime, root, cap, degree):
    spectra={}
    for parity in range(2):
        row=tuple(center((-1)**parity * pow(root,j,prime),prime)
                  for j in range(parity,n,2))
        for b in range(cap+1):
            spectra[parity,b]=Spectrum(row,prime,b,degree)
    by_energy={}
    for e in range(1,cap+1):
        labels=[]
        for a in range(e+1):
            left,right=spectra[0,a],spectra[1,e-a]
            for r in sorted(left.witnesses.keys() & right.witnesses.keys()):
                labels.append((a,r))
        if labels:
            by_energy[e]=labels
    if not by_energy:
        print(f"n={n} p={prime} degree={degree}: no common signed residue through {cap}")
        return []
    e=min(by_energy)
    labels=by_energy[e]
    records=[]
    for index,(a,r) in enumerate(labels):
        left=spectra[0,a].word(r)
        right=spectra[1,e-a].word(r)
        x=tuple(t for pair in zip(left,right) for t in pair)
        assert sum(v*v for v in x)==e
        assert sum(v*pow(root,j,prime) for j,v in enumerate(x))%prime==0
        recovered=(sum(v*v for v in x[::2]),
                   center(sum(v*pow(root,2*i,prime) for i,v in enumerate(x[::2])),prime))
        assert labels.index(recovered)==index
        records.append(x)
    assert len(records)==len(set(records))
    # The explicit original-lattice audit starts only after acquiring every label and word.
    audit=[]
    for x in product(range(-isqrt(e),isqrt(e)+1),repeat=n):
        q=sum(v*v for v in x)
        if 0<q<=e and sum(v*pow(root,j,prime) for j,v in enumerate(x))%prime==0:
            audit.append((q,x))
    assert e==min(q for q,_ in audit)
    assert set(records) <= {x for _,x in audit}
    print(f"n={n} p={prime} omega={root} entering cap={cap} degree={degree}")
    print(f"first joint signed shell={e}, uniform labels={labels}, first word={records[0]}")
    print(f"audit: {len(audit)} minimum words, prepared support={len(records)}, shell mass=1")
    print("charged passes",dict(work))
    return records


if __name__ == "__main__":
    incumbent=(1,2,3,0)
    assert sum(x*2**i for i,x in enumerate(incumbent)) % 17 == 0
    run(4,17,2,sum(x*x for x in incumbent),8)
