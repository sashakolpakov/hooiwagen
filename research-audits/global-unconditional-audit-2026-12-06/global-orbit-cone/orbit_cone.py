"""Exact marked SVP with rational orbit-cone cuts; no QP runtime claim."""
from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path
from time import perf_counter
import json, shutil, subprocess, sys
from sympy import Matrix
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'experiments'))
from exact_svp import energy,ldl,matmul,matrix_vector,transpose


def identity(d):
    return tuple(tuple(int(i==j) for j in range(d)) for i in range(d))


def integer_matrix(a):
    assert all(v.q==1 for v in a)
    return tuple(tuple(int(a[i,j]) for j in range(a.cols)) for i in range(a.rows))


def marked_powers(g,j,n):
    d=len(g)
    if n<1 or n&(n-1) or d%n:
        raise ValueError('Require dyadic field degree dividing dimension')
    assert matmul(transpose(j),matmul(g,j))==g
    powers=[identity(d)]
    for _ in range(2*n):
        powers.append(matmul(powers[-1],j))
    assert powers[n]==tuple(tuple(-int(i==k) for k in range(d)) for i in range(d))
    assert powers[-1]==identity(d)
    return powers[:-1]


def lll_only(g):
    d=len(g)
    literal='['+';'.join(','.join(str(v) for v in row) for row in g)+']'
    script=('default(realprecision,100);\n'+f'taskgram={literal};\n'
            'tasku=qflllgram(taskgram);\n'+
            f'print(vector({d},i,vector({d},j,tasku[i,j])));\n')
    run=subprocess.run([shutil.which('gp') or '/opt/homebrew/bin/gp','-fq'],
                       input=script,text=True,capture_output=True,timeout=15)
    if run.returncode:
        raise RuntimeError(run.stderr[-1000:])
    u=tuple(tuple(row) for row in json.loads(run.stdout.strip()))
    assert len(u)==d and all(len(row)==d for row in u)
    assert all(isinstance(v,int) for row in u for v in row)
    assert abs(Matrix(u).det())==1
    return u


def prepare(gram,action,degree,use_lll=True):
    started=perf_counter()
    g=tuple(tuple(int(v) for v in row) for row in gram)
    j=tuple(tuple(int(v) for v in row) for row in action)
    d=len(g)
    assert all(len(row)==d for row in g+j) and g==transpose(g)
    marked_powers(g,j,degree)
    u=lll_only(g) if use_lll else identity(d)
    h=matmul(transpose(u),matmul(g,u))
    jj=integer_matrix(Matrix(u).inv()*Matrix(j)*Matrix(u))
    powers=marked_powers(h,jj,degree)
    lower,diagonal=ldl(h)
    bound=min(h[i][i] for i in range(d))
    col=next(i for i in range(d) if h[i][i]==bound)
    witness=tuple(int(i==col) for i in range(d))
    assert energy(h,witness)==bound>0
    return dict(gram=g,action=j,degree=degree,basis=u,reduced_gram=h,
                reduced_action=jj,powers=powers,lower=lower,diagonal=diagonal,
                initial_bound=bound,initial_witness=witness,
                preparation_seconds=perf_counter()-started)


def cone_rows(p,mode):
    h=p['reduced_gram']; d=len(h)
    lower,diagonal=p['lower'],p['diagonal']
    if mode=='none':
        return [],dict(separator_bits=0,cone_rows=0)
    if mode=='coordinate':
        weights=[int(i==d-1) for i in range(d)]; threshold=Fraction(0)
    elif mode=='lex':
        inv=Matrix(h).inv()
        bounds=[isqrt(int(p['initial_bound']*inv[i,i])) for i in range(d)]
        base=2*max(bounds)+2
        weights=[base**i for i in range(d)]; threshold=Fraction(1)
    else:
        raise ValueError('mode must be none, coordinate or lex')
    rows=[]
    for power in p['powers'][1:]:
        a=[weights[i]-sum(weights[k]*power[k][i] for k in range(d)) for i in range(d)]
        if not any(a):
            assert threshold==0
            continue
        b=[]
        for i in range(d):
            b.append(Fraction(a[i])-sum(lower[i][k]*b[k] for k in range(i)))
        prefix=[]; value=Fraction(0)
        for i in range(d):
            value+=b[i]*b[i]/diagonal[i]; prefix.append(value)
        rows.append((tuple(b),tuple(prefix),threshold))
    return rows,dict(separator_bits=max(abs(v).bit_length() for v in weights),cone_rows=len(rows))


class BudgetStop(Exception):
    pass


def solve_prepared(p,mode='lex',node_limit=100000,time_limit=20):
    started=perf_counter()
    h,u=p['reduced_gram'],p['basis']
    lower,diagonal=p['lower'],p['diagonal']; powers=p['powers']; d=len(h)
    rows,metadata=cone_rows(p,mode); setup=perf_counter()-started
    stats=Counter(); x=[0]*d; r=[Fraction(0)]*d
    best=p['initial_bound']; witness=p['initial_witness']; minima=set()

    def charge():
        stats['enumeration_nodes']+=1
        if stats['enumeration_nodes']>node_limit:
            raise BudgetStop('node limit')
        if perf_counter()-started>time_limit:
            raise BudgetStop('time limit')

    def allows(i,remaining):
        for coeffs,prefix,threshold in rows:
            stats['cone_inequalities_tested']+=1
            tail=sum(coeffs[k]*r[k] for k in range(i+1,d))
            if tail>=threshold:
                continue
            available=remaining*prefix[i] if i>=0 else Fraction(0)
            if available<(threshold-tail)**2:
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
            if total<=best: visit(i-1,total)
        x[i],r[i]=0,Fraction(0)

    reason=None
    try:
        visit(d-1,Fraction(0)); assert minima; status='complete'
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
