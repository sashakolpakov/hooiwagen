"""Independent exact class-count replay using cyclotomic factor splitting."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time
from flint import fmpz_poly, nmod_poly

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
PRIMES=(998244353,1000000007,1000000009)


def negacyclic_norm(coefficients):
    # Product over the roots of X^h+1, after reduction to degree <h.
    current=list(coefficients)
    h=len(current)
    assert h and h&(h-1)==0
    while h>1:
        half=h//2
        even=fmpz_poly(current[::2]); odd=fmpz_poly(current[1::2])
        product=even*even-fmpz_poly([0,1])*odd*odd
        current=[int(product[i])-int(product[i+half]) for i in range(half)]
        h=half
    return current[0]


def independent_resultant(coefficients):
    # X^d-1=(X-1) product_{h=1,2,...,d/2}(X^h+1).
    d=len(coefficients)
    value=sum(coefficients)
    h=1
    factors=[]
    while h<d:
        reduced=[sum(((-1)**(j//h))*coefficients[j]
                     for j in range(i,d,h)) for i in range(h)]
        factor=negacyclic_norm(reduced)
        factors.append(factor)
        value*=factor
        h*=2
    return value,factors


def audited_relative(record):
    n=record['n'];conductor=2*n;d=n//2
    # Generate successive residues by multiplication, independently of pow(5,j,Q).
    residues=[];a=1
    for _ in range(d):
        residues.append(a);a=(5*a)%conductor
    assert a==1 and len(set(residues))==d
    coefficients=[conductor-2*a for a in residues]
    resultant,factors=independent_resultant(coefficients)
    relative=Fraction(conductor*abs(resultant),(2*conductor)**d)
    assert relative.denominator==1
    hminus=relative.numerator
    assert hminus==record['h_minus']
    assert hminus.bit_length()==record['h_minus_bits']
    assert abs(resultant).bit_length()==record['intermediate_resultant_bits']
    for prime in PRIMES:
        f=nmod_poly([-1]+[0]*(d-1)+[1],prime)
        g=nmod_poly(coefficients,prime)
        assert int(f.resultant(g))==resultant%prime
    return hminus,{'n':n,'exact_h_minus_matches':True,
                   'cyclotomic_norm_factors':len(factors)+1,
                   'direct_finite_field_resultant_primes':list(PRIMES)}


def certified_bases(expected):
    script='for(i=1,4,n=2^i;b=bnfinit(polcyclo(2*n),1);print(n,":",b.no,":",bnfcertify(b)));\n'
    run=subprocess.run(['gp','-q','-f','-s','512000000'],input=script,
                       text=True,capture_output=True,check=True,timeout=30)
    actual={1:1}
    for line in run.stdout.strip().splitlines():
        n,h,cert=map(int,line.split(':'));assert cert==1;actual[n]=h
    assert actual=={r['n']:r['class_number'] for r in expected}
    return [{'n':n,'class_number':h,'independently_certified':True} for n,h in sorted(actual.items())]


def exact_bound(hminus,n,bases,record):
    # Use rational comparison and repeated doubling, not root's bit-length estimate.
    covered=sum(Fraction(4*b['class_number'])*2**(n//b['n']) for b in bases)
    fraction=covered*2**(n//2+1)/hminus
    assert covered.denominator==1
    assert covered.numerator==record['covered_class_upper_bound']
    assert fraction==Fraction(record['fraction_numerator'],record['fraction_denominator'])
    saving=0
    if fraction<=1:
        shifted=fraction
        while 2*shifted<=1:
            saving+=1;shifted*=2
        assert shifted<=1 and 2*shifted>1
    assert saving==record['power_of_two_saving']
    return {'coverage_upper_bound_matches':True,'fraction_matches':True,
            'independent_power_of_two_saving':saving,
            'bound':f'at most 2^(-{saving})' if saving else 'trivial'}


def graph_values_check():
    file=HERE.parent/'graph_relative_descent_values.json'
    records=json.loads(file.read_text());H=[2,-1,2,-4,7,1,5,-2]
    for row in records:
        m=row['m'];e=8//m;cap=4*m;valuations=[]
        for j in range(1,e):
            values=H[j::e];v=0
            while v<cap and sum(values)%2==0:
                constant=(values[0]-sum(values[1:]))//2
                divided=[constant]
                for a in values[1:]:divided.append(divided[-1]+a)
                assert [divided[0]+divided[-1]]+[divided[i]-divided[i-1] for i in range(1,m)]==values
                values=divided;v+=1
            valuations.append(v)
        t=min(valuations);a=e*(cap-t);energy=sum(H[j]**2 for j in range(8) if j%e)
        assert valuations==row['foreign_valuations'] and t==row['t']
        assert a==row['a'] and min(e,a)==row['c']
        assert energy==row['foreign_energy']
        assert Fraction(1-3*energy,2)==Fraction(row['mean_schur_numerator'],row['mean_schur_denominator'])
    return {'natural_and_free_graph_chart_values_independently_verified':len(records)}


if __name__=='__main__':
    started=time.monotonic();source=HERE/'results.json';saved=json.loads(source.read_text())
    bases=certified_bases(saved['base_class_numbers'])
    records=[]
    for record in saved['relative_class_numbers']:
        hminus,result=audited_relative(record)
        if record['n']>16:result.update(exact_bound(hminus,record['n'],bases,record))
        records.append(result)
    hashes={name:sha256((ROOT/name).read_bytes()).hexdigest()==digest
            for name,digest in saved['source_sha256'].items()}
    result={'source_sha256':sha256(source.read_bytes()).hexdigest(),
            'method':'Separate cyclotomic-factor integer norm product, direct finite-field resultants, and rational doubling for final bounds; root code never imported.',
            'base_class_numbers':bases,'relative_class_numbers':records,
            'frozen_source_hashes_match_current':hashes,**graph_values_check(),
            'seconds':time.monotonic()-started,'all_independent_checks_passed':True}
    (HERE/'independent_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('relative_class_numbers','base_class_numbers')},indent=2))
    print([(r['n'],r.get('bound')) for r in records])
