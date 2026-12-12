#!/usr/bin/env python3
"""Peel distinct physical words using parity queries on literal bit cylinders.

Only the direct original-ball audit uses unmasked integer counts. The
preparation tries preset geometric output budgets. Its count oracle uses
explicit sparse child tables over F_2 and one common prime-residue window.
"""

import argparse
from collections import Counter
from itertools import combinations
from math import isqrt

from pivot_bit_gram_state import BitWindow
from pivot_residue_state import PivotSource, ball


def subsets(indices):
    for size in range(len(indices)+1):
        yield from combinations(indices,size)


class Peeler:
    def __init__(self, reader, arm, window):
        self.reader, self.arm, self.window = reader, arm, window
        self.src = reader.src
        self.output = {}
        self.stats = Counter()
        self.positive = {}
        self.pattern_parities = {}
        self.active = []
        self.base = 0
        for i in range(self.src.n):
            if i==arm.pivot:
                digits=[arm.digit]
            else:
                energy=arm.left_energy if i<arm.pivot else arm.right_energy
                digits=range(-isqrt(energy),isqrt(energy)+1)
            for b in range(reader.bits):
                index=i*reader.bits+b
                values={(d+reader.offset)>>b & 1 for d in digits}
                if len(values)>1:
                    self.active.append(index)
                elif 1 in values:
                    self.base |= 1<<index

    def raw_positive(self, ones):
        if ones not in self.positive:
            self.positive[ones]=self.reader.measure(self.arm,self.window,ones)
        return self.positive[ones]

    def reading(self, ones, zeros):
        """Expand absent bits via 1+bit over F_2, then remove known words."""
        self.stats['residual_literal_requests']+=1
        key=ones,zeros
        if key not in self.pattern_parities:
            raw=0
            for subset in subsets(zeros):
                union=tuple(sorted(ones+subset))
                raw ^= self.raw_positive(union)
            self.pattern_parities[key]=raw
            self.stats['literal_expansions']+=1<<len(zeros)
        result=self.pattern_parities[key]
        if self.output:
            yes=sum(1<<i for i in ones)
            no=sum(1<<i for i in zeros)
            result ^= sum((bits&yes)==yes and (bits&no)==0 for bits in self.output) & 1
        return result

    def verified_xor(self, ones, zeros):
        if not self.reading(ones,zeros):
            return None
        mask=self.base | sum(1<<i for i in ones)
        for i in self.active:
            if i in ones or i in zeros:
                continue
            if self.reading(tuple(sorted(ones+(i,))),zeros):
                mask |= 1<<i
        self.stats['candidate_checks']+=1
        if mask in self.output:
            return None
        word_mask=(1<<self.reader.bits)-1
        x=tuple(((mask>>(i*self.reader.bits))&word_mask)-self.reader.offset
                for i in range(self.src.n))
        if sum(d*d for d in x)!=self.reader.grade:
            return None
        if sum(d*w for d,w in zip(x,self.src.weights))%self.src.p:
            return None
        actual,label=self.src.arm_label(x)
        if actual!=self.arm or self.src.bin_of(label)!=self.window:
            return None
        return mask,x

    def first(self, depth):
        # A zero positive monomial table through depth implies all literal
        # cylinders through depth have zero parity by multilinearity.
        any_odd=False
        for size in range(depth+1):
            if any(self.reading(bits,()) for bits in combinations(self.active,size)):
                any_odd=True
                break
        if not any_odd:
            return None
        for size in range(depth+1):
            for pins in combinations(self.active,size):
                for zero_pins in subsets(pins):
                    one_pins=tuple(i for i in pins if i not in zero_pins)
                    candidate=self.verified_xor(one_pins,zero_pins)
                    if candidate is not None:
                        return candidate
        return None

    def run(self, limit):
        for budget in range(1,limit+1):
            if budget!=limit and budget & (budget-1):
                continue
            depth=min(len(self.active),budget.bit_length()-1)
            while len(self.output)<budget:
                candidate=self.first(depth)
                if candidate is None:
                    break
                bits,x=candidate
                self.output[bits]=x
        return set(self.output.values())


def run(n,p,omega,limit):
    src=PivotSource(n,p,omega)
    src.q=2
    a=1
    while (a+1)**n<=p:
        a+=1
    cap=n*a*a
    charges=Counter()
    prices=Counter()
    grades=[]
    for e in range(1,cap+1):
        words=set()
        reader=BitWindow(src,e)
        windows = 0
        observed = {}
        for arm in src.arms(e):
            for win in range(src.bins):
                windows+=1
                peel=Peeler(reader,arm,win)
                recovered=peel.run(limit)
                assert not words.intersection(recovered)
                words.update(recovered)
                charges.update(peel.stats)
                if recovered:
                    observed[arm,win]=recovered
        prices.update(reader.cost)
        grades.append((e,windows,len(words)))
        if words:
            break
    else:
        raise RuntimeError('preset output bound found no verified word')
    ordered=tuple(sorted(words))
    inverse={x:i for i,x in enumerate(ordered)}
    assert all(ordered[inverse[x]]==x for x in ordered)
    genuine=set()
    audited=0
    for x in ball(n,e):
        audited+=1
        if any(x) and sum(d*w for d,w in zip(x,src.weights))%p==0:
            assert sum(d*d for d in x)==e
            genuine.add(x)
    assert words<=genuine
    exact_windows=Counter()
    exact_fibers=Counter()
    for x in genuine:
        arm,r=src.arm_label(x)
        exact_windows[arm,src.bin_of(r)] +=1
        exact_fibers[arm,r] +=1
    assert all(len(observed.get(k,()))==v for k,v in exact_windows.items() if v<=limit)
    even_occupied=sum(v%2==0 for v in exact_windows.values())
    omitted=len(genuine-words)
    return dict(input=(n,p,omega),q=src.q,output_budget=limit,
                grades_windows_words=grades,first_energy=e,uniform_states=len(words),
                audited_omitted=omitted,even_occupied_windows=even_occupied,
                true_window_multiplicities=dict(sorted(Counter(exact_windows.values()).items())),
                largest_same_label_fiber=max(exact_fibers.values()),
                parity_oracle=dict(prices),readout_work=dict(charges),
                unmarked_child_costs=dict(src.charges),audit_ball_words=audited)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--budget',type=int,default=4)
    args=parser.parse_args()
    if args.budget<1:
        parser.error('budget must be positive')
    print(run(8,113,35,args.budget))
