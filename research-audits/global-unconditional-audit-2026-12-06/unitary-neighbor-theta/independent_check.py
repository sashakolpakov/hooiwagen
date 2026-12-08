"""All-coset syndrome DP; no scalar-norm filter, orbit shortcut, or solver import."""
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import signal
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]


def timed_out(signum,frame):
    raise TimeoutError('independent all-coset replay exceeded 30 seconds')


def evaluate(poly,x,mod):
    acc=0
    for coefficient in reversed(poly):
        acc=(acc*x+coefficient)%mod
    return acc


def main():
    started=time.monotonic()
    signal.signal(signal.SIGALRM,timed_out);signal.alarm(30)
    source=HERE/'results.json'
    original=json.loads(source.read_text())
    expected=[case for case in original['cases'] if case['n']==32]
    assert len(expected)==1
    expected=expected[0]
    n,p,r,B=32,193,94,4
    assert (expected['n'],expected['p'],expected['r'],expected['B'])==(n,p,r,B)
    assert expected['status']=='complete'
    modulus=p*p
    lifted=[r+p*j for j in range(p) if pow(r+p*j,n,modulus)==modulus-1]
    assert len(lifted)==1
    rho=lifted[0]
    roots=[pow(r,2*j+1,p) for j in range(n)]
    assert len(set(roots))==n
    reciprocal=pow(r,-1,p)
    powers=[pow(r,j,p) for j in range(n)]
    residue=[pow(n,-1,p)*a%p for a in powers]
    width=isqrt(B)+1
    options_range=range(-width,width+1)
    theta=[0]*(B+1);cosets=[]
    transitions=accepted=states_processed=0;peak=0
    for t in range(p):
        if t==0:
            centered=[0]*n;k0=0;cap=B;target=0
        else:
            centered=[((t*a+p//2)%p)-p//2 for a in residue]
            assert all(evaluate(centered,s,p)==0 for s in roots if s!=reciprocal)
            evaluated=evaluate(centered,rho,modulus)
            assert evaluated%p==0
            target=(-evaluated//p)%p
            squared=sum(a*a for a in centered)
            assert squared%p==0
            k0=squared//p;cap=p*B-k0
        counts=[0]*(B+1)
        if cap<0:
            cosets.append({'t':t,'theta':counts,'skipped_by_coordinate_minimum':True})
            continue
        # Integer key encodes BOTH accumulated cost and direct evaluation syndrome.
        table={0:1}
        for a,power in zip(centered,powers):
            opts=[]
            for u in options_range:
                cost=u*u if t==0 else p*u*u+2*a*u
                assert cost>=0
                if cost<=cap:opts.append((cost,power*u%p))
            new={}
            for key,multiplicity in table.items():
                old_cost,old_syndrome=divmod(key,p)
                states_processed+=1
                for cost,syndrome in opts:
                    transitions+=1
                    next_cost=old_cost+cost
                    if next_cost>cap:continue
                    accepted+=1
                    next_key=next_cost*p+(old_syndrome+syndrome)%p
                    new[next_key]=new.get(next_key,0)+multiplicity
            table=new;peak=max(peak,len(table))
        for key,multiplicity in table.items():
            cost,syndrome=divmod(key,p)
            # Membership selection uses ONLY the independently computed p² syndrome.
            if syndrome!=target:continue
            if t==0:energy=cost
            else:
                energy,remainder=divmod(k0+cost,p)
                assert remainder==0 # consequence checked AFTER membership selection
            assert 0<=energy<=B
            counts[energy]+=multiplicity
        for energy,number in enumerate(counts):theta[energy]+=number
        cosets.append({'t':t,'theta':counts,'k0':k0,'target_syndrome':target})
    assert theta==expected['theta']==[1,0,0,1024,73152]
    assert cosets[0]['theta']==expected['zero_coset_theta']
    minimum=next(i for i in range(1,B+1) if theta[i])
    witness=expected['witness'];numerator=witness['numerator'];denominator=witness['denominator']
    assert len(numerator)==n and denominator==p
    assert evaluate(numerator,rho,modulus)==0
    assert all(evaluate(numerator,s,p)==0 for s in roots if s!=reciprocal)
    energy=Fraction(sum(x*x for x in numerator),denominator**2)
    assert energy==minimum==expected['minimum']
    archived_path=ROOT/'experiments/nonfree_input.json'
    archive=json.loads(archived_path.read_text())
    assert archive['field_degree']==n and archive['prime']==p and archive['root']==r
    from sympy import Matrix,Rational
    matrix=Matrix(archive['coefficient_basis_numerator'])
    rhs=Matrix(numerator)*Rational(archive['basis_denominator'],denominator)
    coordinates=matrix.inv()*rhs
    assert all(x.q==1 for x in coordinates)
    assert matrix*coordinates==rhs
    signal.alarm(0)
    return {'status':'PASS','method':'All 193 residue cosets, separate cost and direct p² membership syndrome; no orbit quotient and no energy-integrality selection.',
            'source_sha256':sha256(source.read_bytes()).hexdigest(),
            'checker_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'archived_basis_sha256':sha256(archived_path.read_bytes()).hexdigest(),
            'n':n,'p':p,'r':r,'B':B,'hensel_root':rho,'residue_cosets_checked':p,
            'theta':theta,'minimum':minimum,'zero_coset_theta':cosets[0]['theta'],
            'nonzero_coset_theta':[theta[i]-cosets[0]['theta'][i] for i in range(B+1)],
            'states_processed':states_processed,'transition_attempts':transitions,
            'accepted_updates':accepted,'peak_states':peak,
            'main_witness_direct_ideal_membership':True,'main_witness_archived_basis_membership':True,
            'main_witness_archived_integer_coordinates':[int(x) for x in coordinates],
            'cosets':cosets,'seconds':time.monotonic()-started}


if __name__=='__main__':
    try:
        output=main()
    except Exception as error:
        signal.alarm(0)
        (HERE/'independent_results.json').write_text(json.dumps({'status':'INCONCLUSIVE','error':repr(error)},indent=2)+'\n')
        raise
    (HERE/'independent_results.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({k:v for k,v in output.items() if k not in ('cosets','main_witness_archived_integer_coordinates')},indent=2))
