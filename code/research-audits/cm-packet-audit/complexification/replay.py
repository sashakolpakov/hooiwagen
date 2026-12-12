"""Pure maximal order, CM scalar extension, and two exact enumerations of its first ball."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
import hashlib
import json
from math import isqrt
from pathlib import Path
import signal
import sys
import time
import traceback

from flint import fmpz_mat, fmpq_mat

HERE=Path(__file__).resolve().parent
EXP=HERE.parents[2]/'experiments'
sys.path.insert(0,str(EXP))
from exact_svp import ldl
from deterministic_gram_lll import lll_basis


def integer_rows(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def identity(n):
    return fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])


def fraction(x):
    return F(int(x.numerator),int(x.denominator))


def block(a,b,c,d):
    return fmpq_mat([x+y for x,y in zip(a.tolist(),b.tolist())]+[x+y for x,y in zip(c.tolist(),d.tolist())])


def integral(m):
    z,d=m.numer_denom()
    if int(d)!=1:
        raise ArithmeticError(f'matrix is not integral (denominator {d})')
    return z


def chart(result):
    # Powers of the lower cyclotomic root form the coefficient basis in each quaternion track.
    x=fmpz_mat([[0,0,0,-1],[1,0,0,0],[0,1,0,0],[0,0,1,0]])
    s=x-x**3; e=identity(4); z=fmpz_mat(4,4)
    assert s*s==2*e and s.transpose()==s
    order=block(2*e,s,z,s)/2
    assert 4*abs(order.det())==1
    twice=integral(2*order)
    # For a+bS, the scalar trace vanishes precisely when a_0=0 and a_1=a_3.
    eq=fmpz_mat([[twice[0,i] for i in range(8)],[twice[1,i]-twice[3,i] for i in range(8)]])
    h,t=eq.transpose().hnf(transform=True)
    assert eq.rank()==2 and abs(t.det())==1 and h==t*eq.transpose()
    injection=fmpz_mat(t.tolist()[2:]).transpose()
    ti=integral(fmpq_mat(t).inv()).transpose()
    leftinv=fmpz_mat(ti.tolist()[2:])
    assert eq*injection==fmpz_mat(2,6) and leftinv*injection==identity(6)
    # A unimodular HNF change identifies every integral solution of the constraints.
    assert all(h[i,j]==0 for i in range(2,8) for j in range(2))
    zero86=fmpz_mat(8,6);zero68=fmpz_mat(6,8)
    assert block(leftinv,zero68,zero68,leftinv)*block(injection,zero86,zero86,injection)==identity(12)
    w=order*injection
    s8=block(s,z,z,s)
    action=integral(fmpq_mat(leftinv)*order.inv()*s8*w)
    g=w.transpose()*w
    assert w*action==s8*w and action**2==2*identity(6) and g*action==action.transpose()*g
    zero=fmpz_mat(6,6);i=identity(6)
    k=block(g,g*action/2,action.transpose()*g/2,g)
    j=integral(block(zero,-i,i,action))
    result.update(pure_dimension=6,extended_dimension=12,pure_saturated_embedding=integer_rows(injection),
                  pure_embedding_left_inverse=integer_rows(leftinv),real_action=integer_rows(action),
                  det_G=str(g.det()),det_2G_K=str((2*k).det()),scaled_gram_denominator=int((2*k).numer_denom()[1]),
                  predictions_match=[2*g.det()==1,(2*k).det()==16])
    # Keep an observed contradiction in the result ledger before any dependent certificate.
    if j.transpose()*k*j!=k or j**4!=-identity(12): raise ArithmeticError('incorrect scalar action')
    gram=integral(2*k)
    result.update(scaled_gram=integer_rows(gram),extended_action=integer_rows(j),
                  pure_gram_numerator=integer_rows(g.numer_denom()[0]),pure_gram_denominator=int(g.numer_denom()[1]))
    return g,action,gram,j


def charge(result,name,count=1):
    result['work'][name]+=count;result['nodes']+=count
    if result['nodes']>2000000:raise TimeoutError('two-million-node budget')


def ball(g,cap,r,name):
    gram,den=fmpq_mat(g).numer_denom();bound=int(den)*cap;size=g.nrows()
    reduction=fmpz_mat(lll_basis(integer_rows(gram)))
    red=reduction.transpose()*gram*reduction;lo,di=ldl(integer_rows(red))
    y=[0]*size;hits={}
    def visit(i,used):
        charge(r,name)
        if i<0:
            x=reduction*fmpz_mat(size,1,y)
            q=F(int((x.transpose()*gram*x)[0,0]),int(den))
            assert q*int(den)==used
            v=tuple(map(int,x.entries()));assert v not in hits
            hits[v]=q;return
        c=sum((lo[j][i]*y[j] for j in range(i+1,size)),F(0));d=c.denominator;a=c.numerator
        radius_squared=(bound-used)*d*d/di[i]
        radius=isqrt(radius_squared.numerator//radius_squared.denominator)
        for y[i] in range(-((radius+a)//d),(radius-a)//d+1):
            visit(i-1,used+di[i]*(y[i]+c)**2)
    visit(size-1,F(0));return hits


def mv(m,x):
    return tuple(int(v) for v in (m*fmpz_mat(len(x),1,x)).entries())


def run(r):
    r['stage']='construct';g,s,m,j=chart(r)
    r['stage']='extended ball';extended=ball(m,2,r,'extended_prefix')
    r['stage']='real ball';real=ball(g,4,r,'real_prefix')
    r['stage']='projections';pairs=Counter();minp=Counter();inct=Counter();allout=set()
    for x,e in extended.items():
        u,v=x[:6],x[6:];b=mv(s,v);a=tuple(2*k+l for k,l in zip(u,b))
        assert real[a]+real[b]==2*e and extended[mv(j,x)]==e
        pairs[(e,real[a],real[b])]+=1
        allout.update(y for y in (a,b) if any(y))
        if e:
            q=min(real[y] for y in (a,b) if any(y));minp[q]+=1
            inct[(e,q)]+=1
    r['stage']='reverse join';by_grade=defaultdict(list)
    for x,q in real.items():by_grade[q].append(x)
    joined=set();passed_pairs=0;parity_rejected=0
    for qa,alist in by_grade.items():
        for qb,blist in by_grade.items():
            if qa+qb>4:continue
            for a in alist:
                for b in blist:
                    charge(r,'join_candidate');sb=mv(s,b)
                    if any((x-y)%2 for x,y in zip(a,b)) or any(z%2 for z in sb):
                        parity_rejected+=1;continue
                    x=tuple((k-l)//2 for k,l in zip(a,b))+tuple(k//2 for k in sb)
                    assert x not in joined and extended[x]==(qa+qb)/2
                    joined.add(x);passed_pairs+=1
    assert joined==set(extended)
    minimum=min(q for q in real.values() if q)
    source_shell={x for x,v in real.items() if v==minimum}
    r.update(status='complete',stage='finished',ball_including_zero=len(extended),ball_histogram={str(q):n for q,n in sorted(Counter(extended.values()).items())},
             real_ball_including_zero=len(real),source_minimum=str(minimum),source_shell_size=len(source_shell),
             unscaled_extended_minimum=str(min(e for e in extended.values() if e)/2),
             projection_pairs=[[str(e),str(a),str(b),k] for (e,a,b),k in sorted(pairs.items())],
             best_nonzero_projection_by_energy=[[str(e),str(q),k] for (e,q),k in sorted(inct.items())],
             unique_nonzero_projections=len(allout),source_minima_hit_by_raw_projections=len(source_shell & allout),
             reverse_join_accepted=passed_pairs,reverse_join_rejected=parity_rejected,
             full_set_sha256=hashlib.sha256(json.dumps(sorted(extended)).encode()).hexdigest())


def main():
    cli=argparse.ArgumentParser();mode=cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--freeze',action='store_true');mode.add_argument('--run',action='store_true');a=cli.parse_args()
    files=[HERE/'replay.py',HERE/'PROTOCOL.md',HERE.parent/'hecke_replay.py',EXP/'quaternion_norm_ideals.gp']+[EXP/x for x in ('exact_svp.py','deterministic_gram_lll.py','scalar_schur.py','sunit_probe.py')]
    doc=dict(source_sha256={file.name:hashlib.sha256(file.read_bytes()).hexdigest() for file in files},
             n=4,scaled_energy_cap=2,real_energy_cap=4,node_cap=2000000,wall_seconds=60)
    manifest=HERE/'manifest.json';result=HERE/'results.json'
    if a.freeze:
        with manifest.open('x') as f:json.dump(doc,f,indent=2);f.write('\n')
        print(hashlib.sha256(manifest.read_bytes()).hexdigest());return
    assert not result.exists() and json.loads(manifest.read_text())==doc
    def timeout(signum,frame):raise TimeoutError('sixty-second wall cap')
    signal.signal(signal.SIGALRM,timeout);signal.alarm(60);start=time.monotonic();r=dict(nodes=0,work=Counter())
    try:run(r)
    except Exception as e:r.update(status='timeout' if isinstance(e,TimeoutError) else 'error',reason=repr(e),traceback=traceback.format_exc())
    finally:signal.alarm(0)
    r['seconds']=round(time.monotonic()-start,6);result.write_text(json.dumps(r,indent=2)+'\n')
    print(r['status'],r['stage'],r['nodes'],r['seconds'])

if __name__=='__main__': main()
