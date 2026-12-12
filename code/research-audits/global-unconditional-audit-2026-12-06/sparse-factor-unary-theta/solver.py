"""Input-only bounded spectral recognition and pinned canonical transfer."""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
import importlib.util
import time
from flint import fmpq, fmpq_mat, fmpz_mat
HERE=Path(__file__).resolve().parent
THETA=HERE.parent/'generic-unitary-theta/solver.py'
def mat(a):return fmpq_mat([[fmpq(F(str(x)).numerator,F(str(x)).denominator) for x in r] for r in a])
def rows(a):return [[str(x) for x in r] for r in a.tolist()]
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def integer(a):
    assert all(x.denominator==1 for r in a.tolist() for x in r)
    return fmpz_mat([[int(x) for x in r] for r in a.tolist()])
def power(a,k):
    out=eye(a.nrows())
    while k:
        if k&1:out=out*a
        a=a*a;k//=2
    return out
def shift(n):return mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
def mult(a):
    n=len(a)
    return mat([[a[(i-j)%n]*(1 if i>=j else -1) for j in range(n)] for i in range(n)])
def conjugate(a):return [a[0]]+[-a[-j] for j in range(1,len(a))]
def multiply(a,b):
    n=len(a);out=[0]*n
    for i,x in enumerate(a):
        if not x:continue
        for j,y in enumerate(b):
            if y:out[(i+j)%n]+=x*y*(1 if i+j<n else -1)
    return out
def positive(g):
    a=[[F(str(x)) for x in r] for r in g.tolist()];n=len(a)
    for k in range(n):
        assert a[k][k]>0
        for i in range(k+1,n):
            for j in range(i,n):a[j][i]=a[i][j]=a[i][j]-a[i][k]*a[k][j]/a[k][k]
def candidates(n,k):
    for support in combinations(range(1,n),k-1):
        for signs in product((-1,1),repeat=k-1):
            a=[0]*n;a[0]=1
            for j,s in zip(support,signs):a[j]=s
            yield a
def preflight(b):
    n=b.nrows();den=lcm(*(int(x.denominator) for r in b.tolist() for x in r));num=integer(den*b)
    joined=fmpz_mat([[int(num[i,j]) for j in range(n)]+[den*int(i==j) for j in range(n)] for i in range(n)])
    rr=[r for r in joined.transpose().hnf().tolist() if any(r)];assert len(rr)==n
    lam=fmpq_mat(fmpz_mat(rr).transpose())/den;index=1/lam.det();assert index.denominator==1
    return num,den,abs(int(index))

def solve(data,checkpoint=lambda x:None):
    start=time.perf_counter();g=mat(data['G']);j=mat(data['J']);n=g.nrows()
    assert n>=2 and n&(n-1)==0 and g.ncols()==n and j.nrows()==j.ncols()==n
    integer(g);integer(j);assert g==g.transpose();positive(g)
    assert power(j,n)==-eye(n) and j.transpose()*g*j==g
    index=min(range(n),key=lambda i:g[i,i]);k=int(g[index,index]);v=mat([[int(i==index)] for i in range(n)])
    orbit=[];w=v
    for _ in range(n):orbit.append([int(w[i,0]) for i in range(n)]);w=j*w
    c=mat(list(map(list,zip(*orbit))));assert c.det()!=0
    alpha=[int((v.transpose()*g*c)[0,z]) for z in range(n)];assert alpha==conjugate(alpha) and alpha[0]==k
    r=dict(status='UNKNOWN',phase='validated',n=n,determinant=str(g.det()),seed_index=index,seed_energy=k,
        seed=[int(v[i,0]) for i in range(n)],orbit=rows(c),autocorrelation=alpha,spectral_budget=3,
        factor_attempts=0,original_input=data)
    def save():r['seconds']=time.perf_counter()-start;checkpoint(r)
    save();odd_sum=sum(alpha[z] for z in range(1,n//2,2))
    r['local_gate']=dict(eligible=n>=4 and k==3,odd_coefficient_sum=odd_sum,passes=n>=4 and k==3 and odd_sum%2==1)
    if r['local_gate']['passes']:
        r.update(status='EXACT',phase='finished',minimum=3,witness=r['seed'],reason='dyadic local norm obstruction below three');save();return r
    if k>3:r.update(phase='finished',reason='spectral energy budget');save();return r
    beta=None
    for word in candidates(n,k):
        r['factor_attempts']+=1
        if multiply(word,conjugate(word))==alpha:beta=word;break
    r['factor_search_complete']=beta is None
    if beta is None:
        r.update(phase='finished',reason='complete bounded integral spectral search found no factor');save();return r
    b=mult(beta)*c.inv();s=shift(n);assert b.transpose()*b==g and b*j==s*b
    r.update(phase='embedded',factor=beta,embedding=rows(b),embedding_verified=True);save()
    if all(x.denominator==1 for rr in b.tolist() for x in rr):
        inverse=b.inv();counts=[1]+[0]*(k-1);attempts=0;found={}
        for e in range(1,k):
            for support in combinations(range(n),e):
                for signs in product((-1,1),repeat=e):
                    word=[0]*n
                    for zz,ss in zip(support,signs):word[zz]=ss
                    attempts+=1;coords=inverse*mat([[x] for x in word])
                    if all(coords[z,0].denominator==1 for z in range(n)):
                        counts[e]+=1
                        if e not in found:found[e]=[int(coords[z,0]) for z in range(n)]
        minimum=next((e for e in range(1,k) if counts[e]),k);witness=found.get(minimum,r['seed'])
        r.update(status='EXACT',phase='finished',minimum=minimum,witness=witness,
            coefficient_shell=dict(cap=k-1,theta=counts,attempts=attempts,witnesses={str(e):v for e,v in found.items()}),
            reason='integral canonical embedding and complete coefficient shells');save();return r
    if g.det()!=1:r.update(phase='finished',reason='acquired canonical lattice is nonunimodular');save();return r
    num,den,idx=preflight(b);r.update(basis_numerator=[[int(x) for x in rr] for rr in num.tolist()],basis_denominator=den,intersection_index=idx,index_limit=512)
    if idx>512:r.update(phase='finished',reason='numerical intersection index budget');save();return r
    r['phase']='theta';save();spec=importlib.util.spec_from_file_location('pinned_unitary_theta',THETA)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    def progress(event):r['theta_checkpoint']=event;save()
    theta=module.theta_from_basis(r['basis_numerator'],den,k-1,progress);assert theta['N']==idx;r['theta']=theta
    if theta['minimum'] is None:minimum=k;witness=r['seed']
    else:minimum=theta['minimum'];witness=theta['minimum_witness']['original_basis_coordinates']
    z=mat([[x] for x in witness]);assert any(witness) and (z.transpose()*g*z)[0,0]==minimum
    r.update(status='EXACT',phase='finished',minimum=minimum,witness=witness,reason='new canonical embedding and complete theta prefix');save();return r
