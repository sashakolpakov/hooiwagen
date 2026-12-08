"""Independent literal integrations and real-ball moments; no producer import."""
import copy,hashlib,json,sys,time
from fractions import Fraction as F
from math import comb,factorial,prod
from pathlib import Path
HERE=Path(__file__).resolve().parent
def decode(a):return {tuple(e):F(c) for e,c in a}
def multiply(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def power(a,k):
    out=[F(1)]
    for _ in range(k):out=multiply(out,a)
    return out
def simplex(polynomial):
    # Literally integrate y from0 to2-x, then x from0 to2; density1/2.
    result=F(0)
    for (a,b),c in polynomial.items():
        for j in range(b+2):
            coefficient=c*F(comb(b+1,j)*2**(b+1-j)*(-1)**j,b+1)
            result+=coefficient*F(2**(a+j+1),a+j+1)/2
    return result
def real_ball_monomial(powers,radius_squared,dimension):
    assert all(k%2==0 for k in powers)
    half=[k//2 for k in powers];degree=sum(half)
    return F(radius_squared**degree*prod(prod(range(1,2*k,2)) for k in half),prod(dimension+2*j for j in range(1,degree+1)))
def verify(data):
    panel=json.loads((HERE/'panel.json').read_text());cases=data['cases'];assert len(cases)==4
    assert data['status']=='PASS' and data['panel_sha256']==hashlib.sha256((HERE/'panel.json').read_bytes()).hexdigest()
    assert [x['id'] for x in cases]==[x['id'] for x in panel['cases']]
    assert panel['cases'][0]==dict(id='real-relative-norm',n=4,m=2,rank=1,cap=1,local_polynomial=[[[0,0],'1'],[[1,1],'1']])
    assert panel['cases'][1]==dict(id='mixed-linear-relative-norm',n=4,m=2,rank=1,cap=1,local_polynomial=[[[1,0],'1'],[[0,1],'1']])
    assert panel['cases'][2]==dict(id='odd-energy-powers',n=2,rank=2,cap=3,powers=[1,2,4],radial_polynomial=['3/8','-1/2','1/8'])
    assert panel['cases'][3]==dict(id='ball-versus-sphere',n=2,rank=1,cap=1,local_polynomial=[[[0,0],'1'],[[1,1],'-1']])
    first=cases[0];local={(0,):F(1),(1,):F(2),(2,):F(2)}
    assert decode(first['local_moment'])==local
    expected={(i,):c for i,c in enumerate(power([F(1),F(2),F(2)],2)) if c}
    assert decode(first['relative_norm_moment'])==decode(first['literal_moment'])==expected
    assert decode(first['literal_product'])=={(0,0,0,0):F(1),(1,0,1,0):F(1),(0,1,0,1):F(1),(1,1,1,1):F(1)}
    literal={(a,b):F(comb(2,a)*comb(2,b)) for a in range(3) for b in range(3)}
    first_mean=simplex(literal);assert first_mean==F(341,45)==F(first['mean'])
    second=cases[1];assert decode(second['local_moment'])=={(1,):F(2)}
    assert decode(second['relative_norm_moment'])==decode(second['literal_moment'])=={(2,):F(4)}
    assert decode(second['literal_product'])=={(1,1,0,0):F(1),(1,0,0,1):F(1),(0,1,1,0):F(1),(0,0,1,1):F(1)}
    second_mean=16*real_ball_monomial([2,0,2,0],2,4);assert second_mean==F(4,3)==F(second['mean'])
    third=cases[2];assert third['primitive_divisor']==8
    vector=third['sharp_witness'];assert vector==[2,1,0,0] and sum(vector)%2==1
    q=sum(x*x for x in vector);assert q==third['witness_energy']==5
    assert F((q-1)*(q-3),third['primitive_divisor'])==1==F(third['witness_value'])
    # Symbolic substitution q=2k+1 gives k(k-1)/2, integer for every k.
    left=[F(0),F(2)];right=[F(-2),F(2)]
    assert [x/8 for x in multiply(left,right)]==[F(0),F(-1,2),F(1,2)]
    radial=[F(3,8),F(-1,2),F(1,8)]
    def physical(coeff):return {(a,k-a,a,k-a):c*comb(k,a) for k,c in enumerate(coeff) for a in range(k+1) if c}
    assert decode(third['polynomial'])==physical(radial)
    output=[];base=None
    assert [x['d'] for x in third['powers']]==[1,2,4]
    for row in third['powers']:
        d=row['d'];coeff=power(radial,2*d);assert decode(row['polynomial'])==physical(coeff)
        # The two complex variables contribute sum_a binomial(k,a)*a!*(k-a)!=(k+1)!.
        expected={(k,):c*factorial(k+1) for k,c in enumerate(coeff) if c}
        assert decode(row['moment'])==expected
        integral=sum(c*F(2,9)*F(3**(k+2),k+2) for k,c in enumerate(coeff))
        t=4*d;dimension=sum(comb(5+k,k)-(comb(3+k,k-2) if k>=2 else 0) for k in range(t+1))
        value=dimension*integral
        assert row['T']==t and row['M']==dimension and F(row['mean'])==integral and F(row['F'])==value
        assert row['passes']==(value<1)
        if d==1:base=value;assert value==F(273,160)
        assert F(row['inherited_power'])==base**d
        output.append(dict(d=d,mean=str(integral),F=str(value),passes=value<1))
    fourth=cases[3];assert decode(fourth['moment'])=={(0,):F(1),(1,):F(-2),(2,):F(2)}
    disk=sum(c/F(k+1) for k,c in enumerate([F(1),F(-2),F(1)]))
    assert disk==F(1,3)==F(fourth['ball_mean']) and F(fourth['sphere_mean'])==(1-1)**2==0
    a=fourth['local_A1'];v=fourth['negative_vector'];assert a==[[0,1],[1,0]] and v==[1,-1]
    assert a[0][0]*a[1][1]-a[0][1]*a[1][0]==-1
    assert sum(v[i]*a[i][j]*v[j] for i in range(2) for j in range(2))==fourth['negative_value']==-2
    assert all(isinstance(x,int) and x>=0 for x in data['counts'].values())
    return dict(first_mean=str(first_mean),second_mean=str(second_mean),powers=output,disk_mean=str(disk),sphere_mean='0',negative_local_eigenvalue_witness=-2)
def main():
    started=time.perf_counter();source=HERE/'run/results.json';data=json.loads(source.read_text());checks=verify(data)
    corruptions=[]
    for kind in ('mean','wick_coefficient','primitive_divisor'):
        bad=copy.deepcopy(data)
        if kind=='mean':bad['cases'][0]['mean']='0'
        elif kind=='wick_coefficient':bad['cases'][2]['powers'][0]['moment'][0][1]='0'
        else:bad['cases'][2]['primitive_divisor']=16
        try:verify(bad)
        except AssertionError:corruptions.append(kind)
        else:raise AssertionError('accepted corruption '+kind)
    freeze=json.loads((HERE/'freeze.json').read_text());assert all(hashlib.sha256((HERE/p).read_bytes()).hexdigest()==h for p,h in freeze['hashes'].items())
    result=dict(status='PASS',checks=checks,corruptions_rejected=corruptions,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),seconds=time.perf_counter()-started)
    with (HERE/'run/independent_results.json').open('x') as stream:json.dump(result,stream,indent=2)
if __name__=='__main__':main()
