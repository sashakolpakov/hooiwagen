#!/usr/bin/env python3
"""Native pivot preparation using a single shared label and modular prefix counts.

The preparation takes a disjoint input-fixed partition of the whole label
circle. No physical fingerprint or true shell is supplied. Sparse child
histograms are explicit and charged. The final, independent audit reads
physical words only after the preparation has fixed its first occupied grade.
"""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt
from random import Random


def first_prime_above(x):
    y = x + 1
    while any(y % t == 0 for t in range(2, isqrt(y) + 1)):
        y += 1
    return y


@dataclass(frozen=True)
class Arm:
    pivot: int
    digit: int
    left_energy: int
    right_energy: int


class PivotSource:
    def __init__(self, n, p, omega, seed=5401, width=None):
        self.n, self.p, self.omega = n, p, omega
        assert n > 1 and (n & (n - 1)) == 0 and pow(omega,n,p) == p-1
        self.k = 4*n*n
        self.q = first_prime_above(self.k)
        self.weights = tuple(pow(omega,i,p) for i in range(n))
        rand = Random(seed)
        self.a, self.b = rand.randrange(1,p), rand.randrange(p)
        self.width = width or (1 << max(0,p.bit_length()-3))
        self.bins = (p + self.width - 1) // self.width
        self.charges = Counter()
        self.hist = lru_cache(None)(self._hist)
        self.count = lru_cache(None)(self._count)

    def _hist(self, lo, hi, grade):
        """Exact graded interval histogram, represented modulo q."""
        self.charges['sparse_child_tables'] += 1
        if lo == hi:
            rows = {0:1} if grade == 0 else {}
        else:
            rows = Counter()
            for d in range(-isqrt(grade), isqrt(grade)+1):
                for r, c in self.hist(lo+1,hi,grade-d*d).items():
                    self.charges['child_histogram_updates'] += 1
                    label = (r + self.weights[lo]*d) % self.p
                    rows[label] = (rows[label] + c) % self.q
            rows = {r:c for r,c in rows.items() if c}
        self.charges['stored_sparse_entries'] += len(rows)
        return rows

    def _slice(self, lo, hi, grade, prefix):
        digits = prefix[lo:hi]
        grade -= sum(d*d for d in digits)
        if grade < 0:
            return {}, 0
        shift = sum(d*self.weights[lo+i] for i,d in enumerate(digits)) % self.p
        return self.hist(lo+len(digits),hi,grade), shift

    def bin_of(self, label):
        return ((self.a*label+self.b) % self.p)//self.width

    def arm_label(self, x):
        e = sum(d*d for d in x)
        left = 0
        for j,d in enumerate(x):
            if 2*(left+d*d) >= e:
                break
            left += d*d
        idx = range(j) if j <= self.n-1-j else range(j+1,self.n)
        return (Arm(j,d,left,e-left-d*d),
                sum(x[i]*self.weights[i] for i in idx)%self.p)

    def arms(self, e):
        for j in range(self.n):
            for d in range(-isqrt(e),isqrt(e)+1):
                if not d:
                    continue
                for el in range((e-1)//2+1):
                    er = e - el - d*d
                    if er < 0 or 2*er > e or (j==0 and el) or (j==self.n-1 and er):
                        continue
                    yield Arm(j,d,el,er)

    def _count(self, arm, window, prefix):
        self.charges['joint_modular_count_calls'] += 1
        j, d = arm.pivot, arm.digit
        if len(prefix)>j and prefix[j]!=d:
            return 0
        left, ls = self._slice(0,j,arm.left_energy,prefix)
        right, rs = self._slice(j+1,self.n,arm.right_energy,prefix)
        if j > self.n-1-j:
            left,right,ls,rs = right,left,rs,ls
        total = 0
        for residue, l in left.items():
            self.charges['short_side_label_probes'] += 1
            shared = (residue+ls)%self.p
            if self.bin_of(shared)==window:
                self.charges['opposing_label_lookups'] += 1
                total += l*right.get((-shared-d*self.weights[j]-rs)%self.p,0)
        return total % self.q

    def unrank(self, e, arm, window, index):
        assert 0 <= index < self.k
        if index >= self.count(arm,window,()):
            return None
        x = ()
        budget = e
        for _ in range(self.n):
            for d in range(-isqrt(budget),isqrt(budget)+1):
                c = self.count(arm,window,x+(d,))
                self.charges['prefix_rank_comparisons'] += 1
                if index < c:
                    x += (d,)
                    budget -= d*d
                    break
                index -= c
            else:
                return None
        if index or budget or sum(w*d for w,d in zip(self.weights,x))%self.p:
            return None
        actual, label = self.arm_label(x)
        return x if actual == arm and self.bin_of(label) == window else None

    def rank(self, e, x):
        arm,r = self.arm_label(x)
        window = self.bin_of(r)
        prefix = ()
        budget, index = e, 0
        for target in x:
            for d in range(-isqrt(budget),target):
                index += self.count(arm,window,prefix+(d,))
            prefix += (target,)
            budget -= target*target
        return arm,window,index


def ball(n, cap):
    def visit(x, remaining):
        if len(x)==n:
            yield x
            return
        for d in range(-isqrt(remaining),isqrt(remaining)+1):
            yield from visit(x+(d,),remaining-d*d)
    return visit((),cap)


def run(n,p,w):
    src = PivotSource(n,p,w)
    a=1
    while (a+1)**n<=p:
        a+=1
    cap=n*a*a
    grade_registers=[]
    for e in range(1,cap+1):
        arms=tuple(src.arms(e))
        slots=[]
        for arm in arms:
            for window in range(src.bins):
                rem=src.count(arm,window,())
                if rem:
                    slots.append((arm,window,min(src.k,rem)))
        grade_registers.append((e,len(arms),len(slots)))
        if slots:
            break
    else:
        raise RuntimeError('fixed window menu has no detected modular grade through cap')
    # Direct-sum state: r indices of each recorded arm/window form one interval.
    # All interval lengths use modular root calls alone. No amplitudes are
    # selected using a physical word. The same state is obtained by rejecting
    # out-of-range ranks in the uniform arms x windows x K rectangle.
    root_cost=src.charges.copy()
    output=[]
    for arm,window,length in slots:
        for index in range(length):
            x=src.unrank(e,arm,window,index)
            assert x is not None and src.rank(e,x)==(arm,window,index)
            output.append(x)
    assert len(set(output))==len(output)
    preparation=src.charges.copy()
    # Independent physical enumeration, after all state amplitudes and ranks.
    true=set()
    audit_words=0
    for x in ball(n,e):
        audit_words+=1
        if any(x) and sum(d*v for d,v in zip(x,src.weights))%p==0:
            assert sum(d*d for d in x)==e
            true.add(x)
    assert true==set(output)
    fibers=Counter(src.arm_label(x) for x in true)
    occupancies=Counter((arm,src.bin_of(r)) for arm,r in fibers)
    window_records=Counter((arm,src.bin_of(r)) for x in true for arm,r in [src.arm_label(x)])
    assert all(src.count(arm,window,())==c%src.q for (arm,window),c in window_records.items())
    return dict(input=(n,p,w),q=src.q,K=src.k,affine_hash=(src.a,src.b),
                width=src.width,bins=src.bins,pigeonhole_cap=cap,
                grades_arms_occupied_windows=grade_registers,first_grade=e,
                physical_outputs=len(output),uniform_probability=Fraction(1,len(output)),
                rectangular_acceptance=Fraction(len(output),len(arms)*src.bins*src.k),
                max_same_arm_label=max(fibers.values()),
                same_arm_label_multiplicities=dict(sorted(Counter(fibers.values()).items())),
                max_distinct_labels_per_window=max(occupancies.values()),
                max_physical_words_per_window=max(window_records.values()),
                root_pricing=dict(root_cost),all_preparation=dict(preparation),
                independent_ball_words=audit_words)


def wrap_control():
    # A fixed later grade exercises genuine modular wrapping. The direct
    # side-word join here is independent of the modular unranker.
    src=PivotSource(8,17,3,width=17)
    e,arm=61,Arm(3,1,30,30)
    rem=src.count(arm,0,())
    found=[src.unrank(e,arm,0,j) for j in range(src.k)]
    accepted=[x for x in found if x is not None]
    assert all(src.rank(e,x)==(arm,0,j) for j,x in enumerate(accepted))
    left=[x for x in ball(3,30) if sum(d*d for d in x)==30]
    right=[x for x in ball(4,30) if sum(d*d for d in x)==30]
    actual={l+(1,)+r for l,r in product(left,right)
            if sum(x*w for x,w in zip(l+(1,)+r,src.weights))%17==0}
    assert len(actual)>src.q and rem==len(actual)%src.q
    assert len(set(accepted))==len(accepted)==min(src.k,rem) and set(accepted)<=actual
    return dict(grade=e,modulus=src.q,actual_words=len(actual),
                modulo_count=rem,distinct_accepted=len(accepted),
                reference_pairs=len(left)*len(right),work=dict(src.charges))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wrap-control',action='store_true')
    args=parser.parse_args()
    for n,p,w in ((8,113,35),(8,881,767),(16,1153,194)):
        print(run(n,p,w))
    if args.wrap_control:
        print('Later-grade modular wrap:', wrap_control())
