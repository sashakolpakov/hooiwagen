"""Expand saved scalar certificates independently; never import their constructor."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from hashlib import sha256
import json

HERE=Path(__file__).resolve().parent

def accumulate(out,sites,value):
    key=frozenset(sites)
    out[key]=out.get(key,F(0))+value
    if not out[key]:del out[key]

def decode(mask):
    return frozenset(i for i in range(mask.bit_length()) if (mask>>i)&1)

def verify(record):
    bits=record['bits']; signed=record['signed']; target=F(record['target'])
    limit=4 if signed else 2; variables=bits+int(signed)
    eq={frozenset():-target}
    for i in range(bits):
        eq[frozenset([i])]=F(2**i)
        if signed:eq[frozenset([i,bits])]=F(-2**(i+1))
    total={};actual_degree=0
    for term in record['certificate']:
        row=term['row']; c=F(term['coefficient'])
        if row[0]=='e':
            sites=decode(row[1]);assert all(i<variables for i in sites)
            assert len(sites)+(2 if signed else 1)<=limit
            for monomial,weight in eq.items():
                union=sites.union(monomial)
                actual_degree=max(actual_degree,len(union))
                accumulate(total,union,c*weight)
        else:
            assert row[0]=='c' and c>=0
            positive,negative=decode(row[1]),decode(row[2])
            assert not positive.intersection(negative)
            assert len(positive)+len(negative)<=limit
            assert all(i<variables for i in positive.union(negative))
            actual_degree=max(actual_degree,len(positive)+len(negative))
            for size in range(len(negative)+1):
                for subset in combinations(sorted(negative),size):
                    accumulate(total,positive.union(subset),c*((-1)**size))
    assert total=={frozenset():F(-1)}
    assert sha256(json.dumps(record['certificate'],sort_keys=True).encode()).hexdigest()==record['certificate_sha256']
    assert len(record['certificate'])==record['rows']
    return {'bits':bits,'target':str(target),'signed':signed,'rows':record['rows'],
            'verified_degree_bound':limit,'actual_expanded_degree':actual_degree,
            'exact_identity':'-1','positive_cylinder_coefficients':True}

if __name__=='__main__':
    path=HERE/'results.json'; saved=json.loads(path.read_text())
    checked=[];truth=0;large=0
    for record in saved['records']:
        bits=record['bits'];target=F(record['target']);top=2**bits-1
        actual=target.denominator==1 and (abs(target)<=top if record['signed'] else 0<=target<=top)
        assert (record['status']=='feasible')==actual
        if bits<=4:
            values={sum(v*(2**i) for i,v in enumerate(word)) for word in product((0,1),repeat=bits)}
            if record['signed']:values=values.union(-v for v in values)
            assert (target in values)==actual
            truth+=1
        if 'certificate' in record:checked.append(verify(record))
        elif record['status']=='refuted':large+=1
    output={'source_sha256':sha256(path.read_bytes()).hexdigest(),
            'saved_certificate_identities_independently_verified':len(checked),
            'small_exhaustive_truth_controls':truth,
            'large_refutation_artifacts_not_regenerated':large,
            'all_record_statuses_match_integer_representability':True,'records':checked}
    (HERE/'independent_results.json').write_text(json.dumps(output,indent=2)+'\n')
    print({k:v for k,v in output.items() if k!='records'})
