"""Acquire multiplicative stabilizers by additive Fourier tests and prepare paired channels.

Only integer counts on ordinary shells and a few cyclotomic conjugates are
used to select the groups. The finite replay explicitly prices child fiber
rank transport and independently checks the uniform matched state.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import gcd, isqrt, lcm
from random import Random

from flint import arb, ctx
from sympy import factorint, primitive_root

from fourier_shell_selection import validate_native
from native_full_lane_join import energy, integer_ball, kernel_incumbent
from tower_seed import evaluate, interleave


class ConjugateTests:
    def __init__(self,n,p,root,cap,seed=78112):
        self.p = p
        self.cap = cap
        self.weights = tuple(pow(root,2*i,p) for i in range(n//2))
        self.generator = int(primitive_root(p))
        self.factors = factorint(p-1)
        self.work = Counter()
        self.rng = Random(seed)
        # Each reply uses the same fixed budget; a union bound also covers all candidates.
        self.trials = (2*max(1,cap)*(p-1).bit_length()).bit_length()+24

    @cache
    def cosine(self,phase):
        return (arb(2*phase)/self.p).cos_pi()

    @cache
    def values(self,t):
        tab=[arb(1)]+[arb(0) for _ in range(self.cap)]
        for h in self.weights:
            new=tab[:]
            for x in range(1,isqrt(self.cap)+1):
                factor=2*self.cosine(t*h*x%self.p)
                for e in range(x*x,self.cap+1):
                    new[e]+=factor*tab[e-x*x]
            tab=new
        self.work["ordinary_frequency_transfers"]+=1
        return tab

    def invariant(self,e,h):
        self.work["group_membership_tests"]+=1
        nword=self.values(0)[e]
        bound=(2*nword).upper()
        if not bound>0:
            return True
        threshold=arb(1)/(2*bound)
        for _ in range(self.trials):
            t=self.rng.randrange(1,self.p)
            diff=self.values(t)[e]-self.values(t*h%self.p)[e]
            assert diff.rad()<threshold/8
            self.work["conjugates_checked"]+=1
            if abs(diff)>threshold:
                return False
        return True

    @cache
    def order(self,e):
        d=1
        for prime,valuation in self.factors.items():
            subgroup=1
            for _ in range(valuation):
                subgroup*=int(prime)
                h=pow(self.generator,(self.p-1)//subgroup,self.p)
                if not self.invariant(e,h):
                    break
                d*=int(prime)
        return d


def subgroup(p,g,size):
    """Explicit list for the small finite transport audit only."""
    gen=pow(g,(p-1)//size,p)
    return [pow(gen,i,p) for i in range(size)]


def pair_audit(n,p,root,cap,selected=None):
    tests=ConjugateTests(n,p,root,cap)
    ctx.prec=max(128,32+2*n*(cap+1).bit_length())
    splits=(selected if selected is not None else
            [(e,f) for e in range(1,cap) for f in range(1,cap+1-e)])
    energies=sorted({v for pair in splits for v in pair})
    ranks={e:tests.order(e) for e in energies}
    group={d:subgroup(p,tests.generator,d) for d in set(ranks.values())}
    print(f"input {(n,p,root)}, cap {cap}, acquired orders {ranks}; {dict(tests.work)}")

    # Price finite conditional rank and unrank on actual physical words.
    by={e:defaultdict(list) for e in energies}
    half_count=0
    for w in integer_ball(n//2,max(energies)):
        half_count+=1
        e=energy(w)
        if e in by:
            r=evaluate(w,root*root,p)
            by[e][r].append(tuple(w))
    for e,fibers in by.items():
        for words in fibers.values():
            words.sort()
        direct=0
        for h in range(1,p):
            direct+=int(all(len(fibers.get(h*r%p,()))==len(words) for r,words in fibers.items()))
        assert direct==ranks[e]

    total=Fraction()
    accepted=Fraction()
    weighted=Counter()
    addresses=defaultdict(set)
    per_energy=Counter()
    rank_moves=positive_pairs=0
    descriptions=[]
    for e,f in splits:
        L,R=ranks[e],ranks[f]
        D=lcm(L,R)
        total+=Fraction(sum(map(len,by[e].values()))*sum(map(len,by[f].values())),D)
        # The general decoder can instead decompose a discrete logarithm by integer Bezout.
        correction={}
        for hL in group[L]:
            for hR in group[R]:
                correction.setdefault(hL*pow(hR,-1,p)%p,(hL,hR))
        assert len(correction)==D
        exact=coarse=0
        for a,wa in by[e].items():
            if not a: continue
            for b,wb in by[f].items():
                if not b: continue
                positive_pairs+=len(wa)*len(wb)
                delta=-root*b*pow(a,-1,p)%p
                if delta==1:
                    exact+=len(wa)*len(wb)
                if delta not in correction:
                    continue
                hL,hR=correction[delta]
                assert hL*a%p==(-root*hR*b)%p
                corrected_left=by[e][hL*a%p]
                corrected_right=by[f][hR*b%p]
                assert len(wa)==len(corrected_left) and len(wb)==len(corrected_right)
                for i in range(len(wa)):
                    for j in range(len(wb)):
                        word=interleave(corrected_left[i],corrected_right[j])
                        assert evaluate(word,root,p)==0 and energy(word)==e+f
                        raw_left=hL*a*pow(hL,-1,p)%p
                        raw_right=hR*b*pow(hR,-1,p)%p
                        recovered=(by[e][raw_left][corrected_left.index(word[::2])],
                                   by[f][raw_right][corrected_right.index(word[1::2])])
                        assert recovered==(wa[i],wb[j])
                        assert delta not in addresses[word]
                        addresses[word].add(delta)
                        weighted[word]+=Fraction(1,D)
                        per_energy[e+f]+=Fraction(1,D)
                        rank_moves+=1
                coarse+=len(wa)*len(wb)
        assert coarse==D*exact
        accepted+=Fraction(coarse,D)
        if exact:
            descriptions.append((e,f,L,R,D,exact,coarse))
    assert all(mass==1 for mass in weighted.values())
    for word,offsets in addresses.items():
        e,f=energy(word[::2]),energy(word[1::2])
        expected=lcm(ranks[e],ranks[f])
        assert offsets==set(subgroup(p,tests.generator,expected))
    assert accepted==len(weighted)
    assert sum(per_energy.values())==accepted
    print(f"occupied (left energy,right energy,left order,right order,product order,exact,coarse) {descriptions}")
    print(f"actual conditional rank audit {half_count} half words, {positive_pairs} raw "
          f"nonzero-label pairs, {rank_moves} corrected pairs; "
          f"{len(weighted)} clean physical outputs, normalizer {total}, coarse acceptance "
          f"{accepted/total if total else 0}")
    if accepted:
        print(f"conditional physical energy probabilities {sorted((q,v/accepted) for q,v in per_energy.items())}")
    if selected is None:
        direct={}
        for w in integer_ball(n,cap):
            if (any(w) and evaluate(w,root,p)==0 and evaluate(w[::2],root*root,p)!=0):
                direct[tuple(w)]=1
        assert direct==weighted


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",nargs=3,type=int,default=(8,3217,279))
    parser.add_argument("--extra",action="store_true",help="also test an above-minimum asymmetric pair")
    args=parser.parse_args()
    n,p,omega=args.input
    validate_native(n,p,omega)
    B=energy(kernel_incumbent(p,[pow(omega,i,p) for i in range(n)]))
    pair_audit(n,p,omega,B)
    if args.extra:
        pair_audit(4,17,9,15,[(2,13)])
