#!/usr/bin/env python3
"""Read native pivot windows via physical bit moments through order 3 or 5.

No physical prefixes are requested. Tables in the modular count oracle are
explicit sparse residues. Independent shell and label audits run last.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import isqrt

from sympy import Matrix, eye

from pivot_residue_state import PivotSource, ball


class BitWindow:
    def __init__(self, src, grade):
        self.src, self.grade = src, grade
        self.offset = isqrt(grade)
        self.bits = (2*self.offset).bit_length()
        self.cost = Counter()
        self.hist = lru_cache(None)(self._hist)
        self.measure = lru_cache(None)(self._measure)

    def _hist(self, lo, hi, energy, pins):
        self.cost['marked_child_tables'] += 1
        if not pins:
            return self.src.hist(lo,hi,energy)
        if lo == hi:
            raise AssertionError('unconsumed bit')
        mask = 0
        start = 0
        while start < len(pins) and pins[start]//self.bits == lo:
            mask |= 1 << (pins[start]%self.bits)
            start += 1
        rows = Counter()
        for d in range(-isqrt(energy),isqrt(energy)+1):
            if ((d+self.offset)&mask) != mask:
                continue
            for r, c in self.hist(lo+1,hi,energy-d*d,pins[start:]).items():
                self.cost['marked_histogram_updates'] += 1
                label=(r+self.src.weights[lo]*d)%self.src.p
                rows[label] = (rows[label]+c)%self.src.q
        return {r:c for r,c in rows.items() if c}

    def _measure(self, arm, window, pins):
        self.cost['queries_order_'+str(len(pins))] += 1
        j=arm.pivot
        assert all(i//self.bits != j for i in pins)
        left=self.hist(0,j,arm.left_energy,tuple(i for i in pins if i//self.bits<j))
        right=self.hist(j+1,self.src.n,arm.right_energy,tuple(i for i in pins if i//self.bits>j))
        if j>self.src.n-1-j:
            left,right=right,left
        out=0
        for r,c in left.items():
            self.cost['shared_label_probes'] += 1
            if self.src.bin_of(r)==window:
                self.cost['opposing_lookups'] += 1
                out+=c*right.get((-r-arm.digit*self.src.weights[j])%self.src.p,0)
        return out%self.src.q

    def marginal(self, arm, window, lo, hi, energy):
        def moment(*features):
            pins=tuple(sorted(set().union(*features)))
            return self.measure(arm,window,pins)

        total=moment(())
        sites=tuple(range(lo*self.bits,hi*self.bits))
        basis=[()]
        gram=Matrix([[total]])
        inv=gram.inv()
        features=[(i,) for i in sites]
        degree=1 if 2*energy<self.grade else 2
        if degree==2:
            features.extend(combinations(sites,2))
        for t in features:
            col=Matrix([moment(u,t) for u in basis])
            diag=moment(t)
            delta=diag-(col.T*inv*col)[0]
            if delta<0:
                return None
            if delta:
                gram=gram.row_join(col).col_join(col.T.row_join(Matrix([[diag]])))
                inv=gram.inv()
                basis.append(t)
        self.cost['marginal_models_degree_'+str(degree)] += 1
        self.cost['largest_feature_rank']=max(self.cost['largest_feature_rank'],len(basis))
        # Joint 0/1 eigenspaces separate the unknown attained bit records.
        pieces=[((),eye(len(basis)))]
        for i in sites:
            marked=Matrix([[moment(u,v,(i,)) for v in basis] for u in basis])
            if marked != marked*inv*marked:
                return None
            next_pieces=[]
            for word,span in pieces:
                for bit in (0,1):
                    null=((marked-bit*gram)*span).nullspace()
                    if null:
                        next_pieces.append((word+(bit,),span*Matrix.hstack(*null)))
            pieces=next_pieces
        points=[]
        for bits,span in pieces:
            if span.cols != 1:
                return None
            digits=tuple(sum(bits[k+b]*(1<<b) for b in range(self.bits))-self.offset
                         for k in range(0,len(bits),self.bits))
            if sum(d*d for d in digits)!=energy:
                return None
            points.append(digits)
        return points

    def recover(self,arm,window):
        if not self.measure(arm,window,()):
            return set()
        left=self.marginal(arm,window,0,arm.pivot,arm.left_energy)
        right=self.marginal(arm,window,arm.pivot+1,self.src.n,arm.right_energy)
        if left is None or right is None:
            self.cost['unresolved_windows'] += 1
            return set()
        out=set()
        for l,r in product(left,right):
            self.cost['physical_candidate_checks'] += 1
            x=l+(arm.digit,)+r
            if sum(d*w for d,w in zip(x,self.src.weights))%self.src.p:
                continue
            if sum(d*d for d in x)!=self.grade:
                continue
            actual,label=self.src.arm_label(x)
            if actual==arm and self.src.bin_of(label)==window:
                out.add(x)
        return out


def run(n,p,omega):
    src=PivotSource(n,p,omega)
    a=1
    while (a+1)**n<=p:
        a+=1
    cap=n*a*a
    aggregate=Counter()
    for e in range(1,cap+1):
        reader=BitWindow(src,e)
        words=set()
        occupied=Counter()
        for arm in src.arms(e):
            for window in range(src.bins):
                out=reader.recover(arm,window)
                if out:
                    occupied[len(out)] += 1
                    assert not words.intersection(out)
                    words.update(out)
        rank=max(aggregate['largest_feature_rank'],reader.cost['largest_feature_rank'])
        aggregate.update(reader.cost)
        aggregate['largest_feature_rank']=rank
        if words:
            break
    else:
        raise RuntimeError('no verified word found by the chosen menu')
    state=tuple(sorted(words))
    inv={x:i for i,x in enumerate(state)}
    assert all(inv[state[i]]==i for i in range(len(state)))
    # Independent original first-shell audit, after physical ranks were fixed.
    checked=0
    actual=set()
    for x in ball(n,e):
        checked+=1
        if any(x) and sum(d*w for d,w in zip(x,src.weights))%p==0:
            assert sum(d*d for d in x)==e
            actual.add(x)
    assert actual==words
    keys=Counter(src.arm_label(x) for x in actual)
    bins=Counter((arm,src.bin_of(r)) for arm,r in keys)
    even_fibers=[(c,arm,r,src.bin_of(r)) for (arm,r),c in keys.items()
                 if c%2==0 and bins[arm,src.bin_of(r)]==1]
    example=max(even_fibers,key=lambda tup:tup[0],default=None)
    return dict(input=(n,p,omega),q=src.q,grade=e,verified_words=len(words),
                window_occupancy=dict(sorted(occupied.items())),
                isolated_zero_parity_fibers=len(even_fibers),largest_example=example,
                work=dict(aggregate),unmarked_hist_work=dict(src.charges),independent_words=checked)


if __name__=='__main__':
    for p,w in ((113,35),(97,8),(881,767)):
        print(run(8,p,w))
