"""Independent ordered-tensor expansion and closed-form checks; no verifier import."""
from fractions import Fraction as F
from itertools import combinations,product
import json
from math import comb,prod
from pathlib import Path
from time import perf_counter
from flint import fmpq_mat

HERE=Path(__file__).resolve().parent
CACHE={}
WORK={'ordered_tensor_pairs':0,'ordered_scalar_multiplications':0,'dual_entries_checked':0,
      'maximum_explicit_tensor_dimension':0,'principal_minors_checked':0}

def tensor_gram(g,k):
    key=(tuple(map(tuple,g)),k)
    if key in CACHE:return CACHE[key]
    d=len(g);words=list(product(range(d),repeat=k))
    def counts(word):return tuple(word.count(i) for i in range(d))
    labels=sorted({counts(word) for word in words});index={a:i for i,a in enumerate(labels)}
    groups=[index[counts(word)] for word in words]
    h=[[0]*len(labels) for _ in labels]
    for a,left in enumerate(words):
        for b,right in enumerate(words):
            WORK['ordered_tensor_pairs']+=1
            value=1
            for x,y in zip(left,right):value*=g[x][y];WORK['ordered_scalar_multiplications']+=1
            h[groups[a]][groups[b]]+=value
    inv=fmpq_mat(h).inv()
    inverse=[[F(str(x)) for x in row] for row in inv.tolist()]
    WORK['maximum_explicit_tensor_dimension']=max(WORK['maximum_explicit_tensor_dimension'],len(labels))
    CACHE[key]=(labels,h,inverse);return CACHE[key]

def coefficients(factors,d):
    p={(0,)*d:1}
    for factor in factors:
        for _ in range(factor['multiplicity']):
            following={}
            for exponent,value in p.items():
                for i,a in enumerate(factor['form']):
                    if a:
                        new=exponent[:i]+(exponent[i]+1,)+exponent[i+1:]
                        following[new]=following.get(new,0)+value*a
            p={e:v for e,v in following.items() if v}
    return p

def independently_psd(matrix):
    n=len(matrix)
    for size in range(1,n+1):
        for indices in combinations(range(n),size):
            WORK['principal_minors_checked']+=1
            minor=fmpq_mat([[str(matrix[i][j]) for j in indices] for i in indices])
            if minor.det()<0:return False
    return True

def main():
    started=perf_counter();panel=json.loads((HERE/'panel.json').read_text())
    records=[json.loads(line) for line in (HERE/'run/results.jsonl').read_text().splitlines()]
    assert len(panel)==len(records)
    checked=[]
    for case,record in zip(panel,records):
        assert case['name']==record['name'];answer=record['result']
        assert answer['status']==case['expected_status']
        if 'expected_excludes' in case:assert answer['excludes']==case['expected_excludes']
        if answer['status']=='incomplete':
            assert answer['excludes'] is None and 'kernel' not in answer
            checked.append({'name':case['name'],'resource_stop_preserved':True});continue
        if answer['status']=='invalid':
            invalid=any(F(a)<0 for a in case['weights'])
            for p,a in zip(case['products'],case['weights']):
                if not F(a):continue
                for factor in p:
                    form=factor['form'];delta=case['coset'];lattice=case['kernel_basis']
                    invalid |= sum(x*y for x,y in zip(form,delta))%2!=1
                    invalid |= any(sum(form[i]*lattice[i][j] for i in range(len(form)))%2
                                   for j in range(len(lattice[0])))
            assert invalid;checked.append({'name':case['name'],'invalidity_independently_checked':True});continue
        count=answer['work']
        assert count.get('coefficient_transition_attempts',0)==sum(count.get(k,0) for k in
                  ('coefficient_capacity_rejects','coefficient_zero_factor_rejects','coefficient_updates'))
        if case['direct_expansion']:
            if case['kind']=='kernel':polys=[case['left'],case['right']]
            else:polys=[p for p,a in zip(case['products'],case['weights']) if F(a)]
            k=sum(f['multiplicity'] for f in polys[0]);d=len(case['gram'])
            assert d<=3 and k<=4
            labels,h,inverse=tensor_gram(case['gram'],k)
            vectors=[]
            for p in polys:
                c=coefficients(p,d);vectors.append([c.get(label,0) for label in labels])
            kernels=[[sum(F(a)*inverse[i][j]*b for i,a in enumerate(v) for j,b in enumerate(w))
                      for w in vectors] for v in vectors]
            if case['kind']=='kernel':
                assert kernels[0][1]==F(answer['kernel']);WORK['dual_entries_checked']+=1
            else:
                supplied=[[F(x) for x in row] for row in answer['kernel']]
                assert kernels==supplied;WORK['dual_entries_checked']+=len(polys)**2
                weights=[F(a) for a in case['weights'] if F(a)]
                remainder=[[(1/weights[i] if i==j else 0)-kernels[i][j] for j in range(len(weights))]
                           for i in range(len(weights))]
                assert independently_psd(remainder)==answer['psd_check']['psd']
            checked.append({'name':case['name'],'ordered_tensor_expansion':True,
                            'explicit_dimension':len(labels)})
        elif 'closed_binomial' in case:
            m=case['closed_binomial']['multiplicity'];u=case['closed_binomial']['u'];v=case['closed_binomial']['v']
            expected=F(sum(comb(m,j)**2*u**j*v**(m-j) for j in range(m+1)),comb(2*m,m))
            assert expected==F(answer['kernel'])
            checked.append({'name':case['name'],'closed_sum_terms':m+1,
                            'answer_numerator_bits':abs(expected.numerator).bit_length(),
                            'answer_denominator_bits':expected.denominator.bit_length()})
        elif 'expected_kernel_power' in case:
            control=case['expected_kernel_power']
            assert F(answer['kernel'])==F(control['base'])**control['exponent']
            checked.append({'name':case['name'],'pure_power_checked':True})
        elif case['name'].startswith('high-dimensional-'):
            k=1024;central=comb(k,k//2)
            expected=[[F(1),F(0),F(0)],[F(0),F(1),F(0)],[F(0),F(0),F(1,central)]]
            assert [[F(x) for x in row] for row in answer['kernel']]==expected
            weights=list(map(F,case['weights']))
            assert all(1/weights[i]>=expected[i][i] for i in range(3))==answer['psd_check']['psd']
            assert case['symmetric_tensor_dimension']==str(comb(64+k-1,k))
            checked.append({'name':case['name'],'orthogonal_repeated_factor_formula':True,
                            'unmaterialized_symmetric_dimension':case['symmetric_tensor_dimension']})
        else:raise AssertionError(case['name'])
        if 'expected_kernel' in case:assert F(answer['kernel'])==F(case['expected_kernel'])
    result={'status':'PASS','cases':checked,'work':WORK,'seconds':perf_counter()-started,
            'imports_verifier':False,'largest_explicit_degree':4,'largest_explicit_ambient_dimension':3}
    with (HERE/'independent_kernel_results.json').open('x') as handle:
        json.dump(result,handle,indent=2,sort_keys=True);handle.write('\n')
    print(json.dumps({'status':'PASS','cases':len(checked),'dual_entries':WORK['dual_entries_checked']}))

if __name__=='__main__':main()
