"""Primitive exact zero-lock lifts, with all quotient reductions recorded."""
from fractions import Fraction as F
from math import gcd,lcm
import random,time
import sympy as sp
from flint import fmpz_mat
from dependencies import ar,ga

def complete(m,n=12):
    j=m.cols
    if not j:return sp.eye(n)
    h,u=fmpz_mat([[int(v) for v in row] for row in m.tolist()]).hnf(transform=True)
    uu=sp.Matrix([[int(u[a,b]) for b in range(n)] for a in range(n)])
    hh=uu*m
    assert hh[j:,:]==sp.zeros(n-j,j) and abs(hh[:j,:].det())==1
    d=sp.eye(n);d[:j,:j]=hh[:j,:]
    b=uu.inv()*d
    assert b[:,:j]==m and abs(b.det())==1 and all(v.q==1 for v in b)
    return b

def quotient(s,m):
    b=complete(m,s.rows);j=m.cols;g=b.T*s*b
    q=g[j:,j:]
    if j:q=q-g[j:,:j]*g[:j,:j].inv()*g[:j,j:]
    return b,q

def conditional(s,m,v):
    value=(v.T*s*v)[0]
    if m.cols:value-=(v.T*s*m*(m.T*s*m).inv()*m.T*s*v)[0]
    return value

def reduced_lift(s,m,v):
    if not m.cols:return v
    mu,piv=ar.gs(ar.frows(m.T*s*m));stars=[]
    for j in range(m.cols):
        w=m[:,j]
        for k in range(j):w=w-sp.Rational(mu[j][k])*stars[k]
        stars.append(w)
    for j in range(m.cols-1,-1,-1):
        val=F((stars[j].T*s*v)[0])/piv[j]+F(1,2)
        nearest=val.numerator//val.denominator
        v=v-nearest*m[:,j]
    return v

def serialize_lll(ll):
    return dict(status=ll['status'],transform=ll['transform'],gram=ar.rows(ar.smatrix(ll['gram'])),
                mu=[[str(v) for v in row] for row in ll['mu']],pivots=list(map(str,ll['pivots'])),counts=ll['counts'])

def solve(bank,cap,index,checkpoint=lambda phase,value:None):
    start=time.monotonic();s=sp.Matrix(bank['full_gram']);p=sp.Matrix(bank['integer_value_basis'])
    action=sp.Matrix(bank['i_action']);threshold=sp.Rational(1,cap**4)
    m=sp.zeros(12,0);steps=[];sparse=[];reductions=[]
    def append(v,reason):
        nonlocal m
        b,q=quotient(s,m);coords=b.inv()*v;tail=coords[m.cols:,0]
        assert all(x.q==1 for x in coords)
        divisor=gcd(*(int(x) for x in tail)) if len(tail) else 0
        if not divisor:return None
        primitive=tail/divisor
        raw=b[:,m.cols:]*primitive;lift=reduced_lift(s,m,raw)
        norm=conditional(s,m,lift)
        assert norm<threshold and norm>0
        entry=dict(rank_before=m.cols,reason=reason,basis_completion=ar.rows(b),
                   quotient_gram=ar.rows(q),input_vector=ar.rows(v),quotient_divisor=divisor,
                   primitive_tail=ar.rows(primitive),unreduced_lift=ar.rows(raw),
                   lift=ar.rows(lift),conditional_norm=str(norm),original_norm=str((lift.T*s*lift)[0]))
        m=m.row_join(lift);complete(m)
        steps.append(entry);return lift
    def pair(v,reason):
        first=append(v,reason)
        if first is not None:append(action*first,reason+'_i_partner')
        if m.cols:
            coordinates=complete(m).inv()*action*m
            assert coordinates[m.cols:,:]==sp.zeros(12-m.cols,m.cols)
        checkpoint('closure_progress',dict(steps=steps,reductions=reductions,sparse=sparse,known_zero_basis=ar.rows(m)))
    rng=random.Random(2026120607+index)
    # C_a has raw coefficients [1,a,a²]; infinity is [0,0,1].
    factors=[[1,a,a*a] for a in range(3)]+[[0,0,1]]
    multipliers=list(map(sp.Rational,bank['multipliers']))
    for trial in range(8):
        a,b=rng.sample(range(4),2);left,right=factors[a],factors[b]
        raw=[]
        for i,j in bank['pairs']:
            raw.append(sp.Rational(left[i]*right[j]+(left[j]*right[i] if i!=j else 0))/multipliers[len(raw)])
        d=lcm(*(v.q for v in raw));coefficient=sp.Matrix([d*v for v in raw]+[0]*6)
        vector=p.inv()*coefficient
        assert all(v.q==1 for v in vector)
        norm=(vector.T*s*vector)[0];passed=bool(norm<threshold)
        sparse.append(dict(trial=trial,factor_indices=[a,b],clearing_denominator=d,
                           physical_bank_coefficients=ar.rows(coefficient),integer_value_coordinates=ar.rows(vector),
                           norm=str(norm),passed=passed))
        if passed and m.cols<12:pair(vector,'sparse_'+str(trial))
    while m.cols<12:
        b,q=quotient(s,m);ll=ar.exact_lll(ar.frows(q));entry=dict(rank_before=m.cols,
            basis_completion=ar.rows(b),quotient_gram=ar.rows(q),lll=serialize_lll(ll))
        candidates=[i for i in range(q.rows) if F(ll['gram'][i][i])<threshold]
        entry['passing_rows']=candidates;entry['minimum_gs_times_cap_power']=str(min(ll['pivots'])*cap**4)
        reductions.append(entry)
        if not candidates:break
        index0=candidates[0];entry['selected_row']=index0
        vector=b[:,m.cols:]*sp.Matrix(ll['transform'][index0])
        pair(vector,'quotient_lll_'+str(len(reductions)-1))
    coeff=p*m;relations=[]
    for j in range(m.cols):relations.append([ga.z(coeff[i,j],coeff[i+6,j]) for i in range(6)])
    return dict(sparse_attempts=sparse,reductions=reductions,steps=steps,
                known_zero_basis=ar.rows(m),gaussian_relations=[[ga.data(v) for v in row] for row in relations],
                rank=m.cols,seconds=time.monotonic()-start,
                counts=dict(sparse_attempts=8,accepted_sparse_attempts=sum(v['passed'] for v in sparse),
                            lll_calls=len(reductions),rank_increases=len(steps)))
