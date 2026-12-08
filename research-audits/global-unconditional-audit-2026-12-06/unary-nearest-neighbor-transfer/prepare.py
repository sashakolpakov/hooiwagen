"""Exact dual-sum intersection, prime syndrome and complete orbit acquisition."""
from fractions import Fraction as F
from math import isqrt
import time
import exact as e

def shift(n):return e.mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
def egcd(a,p):
    r0,r1=a,p;s0,s1=1,0;t0,t1=0,1;steps=[]
    while r1:
        q=r0//r1;steps.append(dict(r0=r0,r1=r1,quotient=q,s0=s0,s1=s1,t0=t0,t1=t1))
        r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1;t0,t1=t1,t0-q*t1
    assert r0==1 and s0*a+t0*p==1
    return dict(steps=steps,gcd=1,s=s0,t=t0,inverse=s0%p)
def ceil_div(a,b):return -((-a)//b)
def prepare_case(data):
    started=time.monotonic();b=e.mat(data['B']);g0=e.mat(data['G0']);j=e.mat(data['J']);g=e.mat(data['G']);n=b.nrows()
    assert n in (2,4,32) and all(a.nrows()==a.ncols()==n for a in (b,g0,j,g));t=shift(n);eye=e.eye(n)
    assert b.det()!=0 and e.integral(g0) and e.integral(j) and e.integral(g)
    assert g0==g0.transpose() and g==g.transpose();p0=e.gs(g0)[1];pp=e.gs(g)[1]
    assert b.transpose()*b==g0 and b*j==t*b and e.mpow(j,n)==-eye
    canonical=3*eye+t+t.transpose()
    assert g==g0*(3*eye+j+j.inv())==b.transpose()*canonical*b
    assert j.transpose()*g*j==g and t.transpose()*canonical*t==canonical
    assert abs(e.frac(b.det()))==1 and e.frac(g0.det())==1
    inverse=b.inv();dual=inverse.transpose();generators=[e.col(dual,k) for k in range(n)]+[e.col(eye,k) for k in range(n)]
    joined=e.lattice(generators);k=e.mat(joined['basis']);h=k.transpose().inv()
    assert e.integral(h) and e.integral(inverse*h)
    p=abs(e.frac(h.det()));assert p.denominator==1;p=int(p)
    assert p==data['expected_index'] and abs(e.frac((inverse*h).det()))==p and e.integral(p*b)
    source_in_k=k.inv()*e.columns(generators);assert e.integral(source_in_k)
    hi=h.inv();assert e.integral(p*hi)
    assert e.integral(hi*t*h)
    index=min(range(n),key=lambda x:(e.frac(g[x,x]),x));word=[int(x==index) for x in range(n)]
    energy=e.energy(g,word);assert energy==data['expected_upper'] and energy.denominator==1
    physical=e.col(b*e.mat([[z] for z in word]),0);assert all(abs(x)<=3 for x in physical)
    if p==1:
        assert h.det() in (1,-1) and e.integral(b)
        a=[0]*n;row=None;generator_column=None;v=[F(0)]*n;lam=None;euclid=None;fractional_coordinate=None;action_difference=[0]*n
        orbits=[dict(representative=0,classes=[0])];prime_trials=[]
    else:
        assert p%2 and p in (5,17,193)
        prime_trials=[d for d in range(2,isqrt(p)+1)];assert all(p%d for d in prime_trials)
        row=next(i for i in range(n) if any(e.frac(hi[i,k]).denominator!=1 for k in range(n)))
        a=[int(p*e.frac(hi[row,k]))%p for k in range(n)];assert any(a)
        assert all(sum(a[i]*int(h[i,k]) for i in range(n))%p==0 for k in range(n))
        generator_column=next(k for k in range(n) if any(x.denominator!=1 for x in e.col(b,k)))
        v=list(e.col(b,generator_column));pv=[int(p*x) for x in v]
        fractional_coordinate=next(i for i,x in enumerate(pv) if x%p)
        tv=e.col(t*e.mat([[x] for x in v]),0);euclid=egcd(pv[fractional_coordinate]%p,p)
        lam=(int(p*tv[fractional_coordinate])*euclid['inverse'])%p
        assert lam and pow(lam,n,p)==p-1 and pow(lam,2*n,p)==1
        difference=e.mat([[x-lam*y] for x,y in zip(tv,v)]);coordinates=hi*difference;assert e.integral(coordinates)
        action_difference=[int(x) for x in e.col(coordinates,0)]
        visited={0};orbits=[dict(representative=0,classes=[0])]
        for c in range(1,p):
            if c in visited:continue
            orbit=[];x=c
            while x not in visited:
                visited.add(x);orbit.append(x);x=(lam*x)%p
            assert x==c and len(orbit)==2*n;orbits.append(dict(representative=c,classes=orbit))
        assert len(visited)==p
    assert len(orbits)==(1,2,3,4)[data['index']]
    cosets=[];contexts=0
    for oi,orbit in enumerate(orbits):
        c=orbit['representative'];r=[];w=[]
        for x in v:
            z=p*c*x;assert z.denominator==1
            residue=(int(z)+(p-1)//2)%p-(p-1)//2;r.append(residue)
            integer_shift=c*x-F(residue,p);assert integer_shift.denominator==1;w.append(int(integer_shift))
        target=sum(x*y for x,y in zip(a,w))%p;digits=[];numerators=[]
        for residue in r:
            ds=list(range(ceil_div(-3*p-residue,p),(3*p-residue)//p+1));ts=[residue+p*z for z in ds]
            assert 1<=len(ds)<=7 and all(abs(z)<=3*p for z in ts);digits.append(ds);numerators.append(ts)
        contexts+=len(digits[0])
        cosets.append(dict(index=oi,representative=c,orbit=orbit['classes'],centered_numerators=r,integer_shift=w,
                           target_syndrome=target,digits=digits,numerators=numerators))
    return dict(input=data,n=n,p=p,T=e.rows(t),canonical_gram=e.rows(canonical),B_inverse=e.rows(inverse),
        G0_pivots=p0,G_pivots=pp,dual_generators=generators,dual_sum=joined,dual_sum_generator_coordinates=e.rows(source_in_k),
        intersection_basis=e.rows(h),intersection_inverse=e.rows(hi),intersection_original_coordinates=e.rows(inverse*h),
        intersection_action=e.rows(hi*t*h),syndrome_row_index=row,syndrome=a,generator_column=generator_column,generator=v,
        fractional_coordinate=fractional_coordinate,euclid=euclid,lambda_value=lam,action_difference_in_intersection=action_difference,
        prime_trial_divisors=prime_trials,orbits=orbits,cosets=cosets,context_count=contexts,
        incumbent=dict(index=index,word=word,energy=energy,physical=physical),input_grid=e.grid(g),
        cost_absolute_bound=45*n*p*p,seconds=time.monotonic()-started)

def parameters(cases,panel):
    lines=['NNIT1',f"{len(cases)} {panel['transition_cap']} {panel['table_payload_cap']}"]
    for case in cases:
        n,p=case['n'],case['p'];upper=int(F(case['incumbent']['energy']))
        lines.append(f"{case['input']['index']} {n} {p} {len(case['cosets'])} {upper}")
        lines.append(' '.join(map(str,case['syndrome'])))
        for coset in case['cosets']:
            lines.append(f"{coset['index']} {coset['representative']} {coset['target_syndrome']}")
            for r,zs,ts in zip(coset['centered_numerators'],coset['digits'],coset['numerators']):
                values=[r,len(zs)]
                for z,t in zip(zs,ts):values.extend((z,t))
                lines.append(' '.join(map(str,values)))
    return '\n'.join(lines)+'\n'
