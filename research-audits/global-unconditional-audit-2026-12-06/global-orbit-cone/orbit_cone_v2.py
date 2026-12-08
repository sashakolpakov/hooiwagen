"""Post hoc optimization of frozen orbit_cone.py: incremental integer tails.

The mathematical cones, row order, search order and node budget are unchanged.
This file does not replace the frozen first implementation or its measurements.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt,lcm
from time import perf_counter
from orbit_cone import (BudgetStop,cone_rows,energy,matrix_vector,prepare)


def integer_cones(p,mode):
    raw,metadata=cone_rows(p,mode)
    lower=p['lower']; d=len(lower); rows=[]; scale_bits=[]
    for coeffs,prefix,threshold in raw:
        scale=1
        for i in range(d):
            for j in range(i,d):
                scale=lcm(scale,(coeffs[i]*lower[j][i]).denominator)
        c=[scale*v for v in coeffs]
        assert all(v.denominator==1 for v in c)
        c=tuple(v.numerator for v in c)
        scaled=tuple(scale*scale*v for v in prefix)
        target=scale*threshold
        assert target.denominator==1
        rows.append((c,tuple((v.numerator,v.denominator) for v in scaled),target.numerator))
        scale_bits.append(scale.bit_length())
    metadata['maximum_cone_scale_bits']=max(scale_bits,default=0)
    return rows,metadata


def solve_prepared(p,mode='lex',node_limit=100000,time_limit=20):
    started=perf_counter()
    h,u=p['reduced_gram'],p['basis']
    lower,diagonal=p['lower'],p['diagonal']; powers=p['powers']; d=len(h)
    rows,metadata=integer_cones(p,mode); setup=perf_counter()-started
    stats=Counter(); x=[0]*d; r=[Fraction(0)]*d; tails=[0]*len(rows)
    best=p['initial_bound']; witness=p['initial_witness']; minima=set()

    def charge():
        stats['enumeration_nodes']+=1
        if stats['enumeration_nodes']>node_limit:
            raise BudgetStop('node limit')
        if perf_counter()-started>time_limit:
            raise BudgetStop('time limit')

    def allows(i,remaining):
        for index,(coeffs,prefix,threshold) in enumerate(rows):
            stats['cone_inequalities_tested']+=1
            gap=threshold-tails[index]
            if gap<=0:
                continue
            numerator,denominator=prefix[i] if i>=0 else (0,1)
            if remaining.numerator*numerator < gap*gap*remaining.denominator*denominator:
                stats['cone_pruned_nodes']+=1
                return False
        return True

    def visit(i,used):
        nonlocal best,witness,minima
        charge()
        remaining=Fraction(best)-used
        if remaining<0 or not allows(i,remaining):
            return
        if i<0:
            if not any(x): return
            stats['nonzero_leaves']+=1
            if mode=='coordinate':
                key=tuple(reversed(x))
                if any(tuple(reversed(matrix_vector(a,x)))>key for a in powers[1:]):
                    stats['leaf_tie_rejections']+=1; return
            exact=energy(h,x)
            assert exact==used and exact<=best
            if exact<best:
                best,minima,witness=exact,set(),tuple(x)
                stats['incumbent_improvements']+=1
            minima.add(tuple(x)); return
        center=sum(lower[j][i]*x[j] for j in range(i+1,d))
        radius2=remaining/diagonal[i]; den,num=center.denominator,center.numerator
        radius=isqrt(radius2.numerator*den*den//radius2.denominator)
        lo,hi=-((radius+num)//den),(radius-num)//den
        if hi-lo+1>node_limit-stats['enumeration_nodes']:
            raise BudgetStop('one interval exceeds remaining node budget')
        for value in sorted(range(lo,hi+1),key=lambda z:abs(den*z+num)):
            x[i]=value; r[i]=Fraction(value)+center
            total=used+diagonal[i]*r[i]*r[i]
            if total<=best:
                additions=[]
                for index,(coeffs,_,_) in enumerate(rows):
                    numerator=coeffs[i]*r[i].numerator
                    quotient,remainder=divmod(numerator,r[i].denominator)
                    assert remainder==0
                    additions.append(quotient); tails[index]+=quotient
                visit(i-1,total)
                for index,increment in enumerate(additions):
                    tails[index]-=increment
        x[i],r[i]=0,Fraction(0)

    reason=None
    try:
        visit(d-1,Fraction(0)); assert minima; status='complete'
        assert not any(tails)
    except BudgetStop as exc:
        status,reason='incomplete',str(exc)
    full=set()
    if status=='complete':
        for v in minima:
            for a in powers if mode!='none' else powers[:1]:
                full.add(matrix_vector(u,matrix_vector(a,v)))
        assert all(any(v) and energy(p['gram'],v)==best for v in full)
        original_witness=next(iter(full))
    else:
        original_witness=matrix_vector(u,witness)
        assert energy(p['gram'],original_witness)==best
    return dict(status=status,reason=reason,minimum=best if status=='complete' else None,
                incumbent=best,initial_bound=p['initial_bound'],witness=original_witness,
                shell=sorted(full),retained_leaves=len(minima),counts=dict(stats),mode=mode,
                preparation_seconds=p['preparation_seconds'],cone_setup_seconds=setup,
                enumeration_seconds=perf_counter()-started-setup,**metadata)


def solve(gram,action,degree,mode='lex',node_limit=100000,time_limit=20,use_lll=True):
    return solve_prepared(prepare(gram,action,degree,use_lll=use_lll),mode,node_limit,time_limit)
