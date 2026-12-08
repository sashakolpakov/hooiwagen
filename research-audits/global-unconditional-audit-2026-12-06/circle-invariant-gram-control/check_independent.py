"""Independent ordered-tensor / complex-feature Gram reconstruction.

No constructor imports and no symbolic-algebra library. All coefficients are
integers or Fraction; complex coefficients are pairs of integers.
"""
from copy import deepcopy
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import product
from math import comb, gcd, isqrt
from pathlib import Path
import json
import sys

if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
BASE_G=[[1,0,0,0],[0,1,0,0],[0,0,4,0],[0,0,0,4]]
BASE_T=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
BASE_D=[[0]*4,[0]*4,[0,0,1,0],[0,0,0,1]]
IDENTITY=[[int(i==j) for j in range(4)] for i in range(4)]
TRANSPORT=[[1,1,1,1],[1,2,3,3],[1,2,2,2],[1,2,3,4]]

def require(ok,message):
    if not ok:raise AssertionError(message)
def mat(a):return [[F(x) for x in row] for row in a]
def tr(a):return list(map(list,zip(*a)))
def mm(a,b):return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]
def mv(a,v):return [sum(x*y for x,y in zip(row,v)) for row in a]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def linear_solve(m,b):
    n=len(m);a=[list(map(F,row))+[F(v)] for row,v in zip(m,b)];pivots=[];r=0
    for c in range(n):
        p=next((i for i in range(r,n) if a[i][c]),None)
        if p is None:continue
        a[r],a[p]=a[p],a[r];pivot=a[r][c];a[r]=[x/pivot for x in a[r]]
        for i in range(n):
            if i!=r and a[i][c]:
                t=a[i][c];a[i]=[x-t*y for x,y in zip(a[i],a[r])]
        pivots.append(c);r+=1
        if r==n:break
    for row in a[r:]:require(not any(row[:-1]) and row[-1]==0,"inconsistent singular system")
    out=[F(0)]*n
    for i,c in enumerate(pivots):out[c]=a[i][-1]
    require(mv(m,out)==list(map(F,b)),"linear solve verification")
    return out,r
def inv(m):return tr([linear_solve(m,[int(i==j) for i in range(len(m))])[0] for j in range(len(m))])
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def poly_mul(a,b):
    out={}
    for e,c in a.items():
        for f,d in b.items():
            g=tuple(x+y for x,y in zip(e,f));v=cm(c,d);old=out.get(g,(0,0));out[g]=(old[0]+v[0],old[1]+v[1])
    return {e:c for e,c in out.items() if c!=(0,0)}
def poly_power(a,k):
    out={(0,0,0,0):(1,0)}
    for _ in range(k):out=poly_mul(out,a)
    return out
def linear_poly(row):return {tuple(int(i==j) for i in range(4)):tuple(c) for j,c in enumerate(row) if tuple(c)!=(0,0)}
def conjugate(p):return {e:(c[0],-c[1]) for e,c in p.items()}
def real_coeff(p):
    require(all(c[1]==0 for c in p.values()),"polynomial is not real")
    return {e:c[0] for e,c in p.items()}
def add_outer(m,p,weight,mons):
    values=[p.get(e,(0,0)) for e in mons]
    for i,a in enumerate(values):
        for j,b in enumerate(values):m[i][j]+=weight*(a[0]*b[0]+a[1]*b[1])
def features(v,k):
    mons=sorted(e for e in product(range(k+1),repeat=4) if sum(e)==k);n=len(mons)
    real_rows=[[(v[i][j]*(1 if i<2 else 2),0) for j in range(4)] for i in range(4)]
    linear=[linear_poly(row) for row in real_rows]
    canonical=[[0]*n for _ in range(n)]
    for word in product(range(4),repeat=k):
        p={(0,0,0,0):(1,0)}
        for a in word:p=poly_mul(p,linear[a])
        add_outer(canonical,p,1,mons)
    z=[linear_poly([(v[2*i][j]*(1 if i==0 else 2),v[2*i+1][j]*(1 if i==0 else 2)) for j in range(4)]) for i in range(2)]
    s=k//2;corrected=[[0]*n for _ in range(n)]
    for a,b in product(range(s+1),repeat=2):
        p=poly_mul(poly_power(z[0],a),poly_power(z[1],s-a))
        p=poly_mul(p,poly_power(conjugate(z[0]),b));p=poly_mul(p,poly_power(conjugate(z[1]),s-b))
        add_outer(corrected,p,comb(s,a)*comb(s,b),mons)
    p=real_coeff(poly_mul(z[1],conjugate(z[1])));require(all(c%4==0 for c in p.values()),"feature projector divisor")
    p={e:(c//4,0) for e,c in p.items()};wp=real_coeff(poly_power(p,s));w=[wp.get(e,0) for e in mons]
    return dict(monomials=mons,canonical=canonical,corrected=corrected,column=w,quadratic=real_coeff(p),canonical_features=4**k,corrected_complex_features=(s+1)**2,z=z)
def diagonal(m,mons):
    out={}
    for i,a in enumerate(mons):
        for j,b in enumerate(mons):
            e=tuple(x+y for x,y in zip(a,b));out[e]=out.get(e,0)+m[i][j]
    return {e:c for e,c in out.items() if c}
def quadratic(g):
    out={}
    for i in range(4):
        for j in range(4):
            e=tuple(int(k==i)+int(k==j) for k in range(4));out[e]=out.get(e,0)+g[i][j]
    return {e:c for e,c in out.items() if c}
def energy(g,v):return dot(v,mv(g,v))

def check_case(record,v,refs):
    require(mat(record['V'])==mat(v),"fixed transport")
    vi=inv(v);require(all(x.denominator==1 for row in vi for x in row),"unimodularity")
    g=mm(tr(v),mm(BASE_G,v));t=mm(vi,mm(BASE_T,v));d=mm(vi,mm(BASE_D,v))
    require(mat(record['G'])==g and mat(record['T'])==t and mat(record['D'])==d,"original geometry")
    require(mm(t,t)==[[-x for x in r] for r in IDENTITY] and mm(tr(t),mm(g,t))==g,"complex action")
    require(mm(d,d)==d and mm(d,t)==mm(t,d) and mm(tr(d),g)==mm(g,d),"orthogonal projector")
    qd=quadratic(mm(g,d));content=reduce(gcd,(abs(int(x)) for x in qd.values()))
    require(record['divisor']==content==4,"false integer divisor")
    witness=list(map(F,record['divisor_attainment_witness']));require(all(x.denominator==1 for x in witness),"divisor witness integrality")
    require(dot(witness,mv(mm(g,d),witness))==4,"divisor attainment")
    p={e:F(c)/4 for e,c in qd.items()}
    require({tuple(r['exponent']):F(r['coefficient']) for r in record['normalized_quadratic']}==p,"normalized polynomial")
    require(len(record['forms'])==2,"degree coverage")
    result=[]
    for form,k in zip(record['forms'],(2,4)):
        ref=refs[k];mons=ref['monomials'];w=ref['column']
        require(form['degree']==k and list(map(tuple,form['monomials']))==mons and list(map(F,form['column']))==w,"column/monomial binding")
        require(ref['quadratic']==p,"feature normalized polynomial")
        for z in ref['z']:
            row=[z.get(tuple(int(i==j) for i in range(4)),(0,0)) for j in range(4)]
            acted=[(sum(row[i][0]*t[i][j] for i in range(4)),sum(row[i][1]*t[i][j] for i in range(4))) for j in range(4)]
            require(acted==[(-a[1],a[0]) for a in row],"circle action on complex features")
        norms={};ranks={}
        q={e:(c,0) for e,c in quadratic(g).items()};qk=real_coeff(poly_power(q,k))
        for kind in ('canonical','corrected'):
            obj=form[kind];m=mat(obj['matrix']);require(m==ref[kind],"feature Gram mismatch")
            require(diagonal(m,mons)==qk,"diagonal polynomial")
            supplied=list(map(F,obj['dual_solution']));require(mv(m,supplied)==w,"supplied singular solve")
            u,rank=linear_solve(m,w);value=dot(w,u)
            require(value==F(obj['dual_norm'])==dot(w,supplied),"dual norm mismatch")
            require(obj['rank']==rank and all(F(x)>=0 for x in obj['psd_pivots']) and sum(bool(F(x)) for x in obj['psd_pivots'])==rank,"PSD rank record")
            # The independent positive feature outer products certify PSD.
            expected=(F(1,8) if k==2 else F(1,96)) if kind=='canonical' else (F(1,16) if k==2 else F(1,256))
            require(value==expected,"predeclared dual value")
            cap=value*3**k;require(F(obj['cap_product'])==cap and obj['excludes_nonzero_integer_column']==(cap<1),"cap test")
            norms[kind]=str(value);ranks[kind]=rank
        require(ranks=={'canonical':len(mons),'corrected':(k//2+1)**2},"predeclared ranks")
        ck=F(comb(k,k//2),2**k);require(F(form['correction_factor'])==ck and F(norms['corrected'])==ck*F(norms['canonical']),"circle normalization")
        result.append(dict(degree=k,dimension=len(mons),ranks=ranks,dual_norms=norms,canonical_features=ref['canonical_features'],corrected_complex_features=ref['corrected_complex_features'],status='PASS'))
    return dict(id=record['id'],forms=result,status='PASS')

def ball(record):
    g=mat(record['G']);gi=inv(g);d=mat(record['D']);v=mat(record['V'])
    bounds=[isqrt((3*gi[i][i]).numerator//(3*gi[i][i]).denominator) for i in range(4)]
    count=0;members=[]
    for x in product(*(range(-b,b+1) for b in bounds)):
        count+=1;e=energy(g,x)
        if e<=3:
            require(mv(d,x)==[0]*4,"cap ball outside projector kernel")
            require(mv(v,x)[2:]==[0,0],"transported ball not in first plane")
            members.append(dict(vector=x,energy=str(e)))
    require(len(members)==9,"complete cap ball count")
    return dict(id=record['id'],bounds=bounds,box_points=count,ball_size=len(members),members=members,status='PASS')

def main():
    p=HERE/'results.json';data=json.loads(p.read_text())
    require(data['protocol']=='circle-invariant-gram-control-v1' and data['cap']==3 and len(data['cases'])==2,"fixed control binding")
    refs={name:{k:features(v,k) for k in (2,4)} for name,v in (('standard',IDENTITY),('unimodular_transport',TRANSPORT))}
    results=[];balls=[]
    for case,(name,v) in zip(data['cases'],(('standard',IDENTITY),('unimodular_transport',TRANSPORT))):
        require(case['id']==name,"fixed case order")
        results.append(check_case(case,v,refs[name]));balls.append(ball(case))
    require(F(data['naive_degree_four_norm'])==F(1,8)**2==F(1,64),"naive squared norm")
    require(F(data['naive_degree_four_cap_product'])==F(81,64) and data['naive_degree_four_exclusion'] is False,"naive failed sufficient test")
    corrupt=[]
    for kind in ('dual_norm','corrected_gram','divisor'):
        bad=deepcopy(data['cases'][0])
        if kind=='dual_norm':bad['forms'][0]['corrected']['dual_norm']='1/17'
        elif kind=='corrected_gram':bad['forms'][1]['corrected']['matrix'][0][0]=str(F(bad['forms'][1]['corrected']['matrix'][0][0])+1)
        else:bad['divisor']=8
        try:check_case(bad,IDENTITY,refs['standard'])
        except AssertionError as e:corrupt.append(dict(kind=kind,rejected=True,reason=str(e)))
        else:raise AssertionError('corruption accepted')
    out=dict(status='PASS',imports_constructor=False,cases=results,complete_balls=balls,corruption_checks=corrupt,results_sha256=sha256(p.read_bytes()).hexdigest(),checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    with (HERE/'independent_results.json').open('x') as f:json.dump(out,f,indent=2);f.write('\n')
    print(json.dumps(dict(status='PASS',cases=2,degrees=2,corruptions=len(corrupt),reference_box_points=sum(b['box_points'] for b in balls))))

if __name__=='__main__':main()
