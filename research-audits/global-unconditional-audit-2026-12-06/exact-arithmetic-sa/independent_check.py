"""Independently rebuild and verify frozen SA artifacts; no LP/scipy/check import."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
N = 12


def terms(poly):
    result = {}
    for sites, coefficient in poly:
        key = frozenset(sites)
        result[key] = result.get(key, 0) + coefficient
    return {key: value for key, value in result.items() if value}


def literal_polys(depth):
    # Expand positive literals times (1-b) by inclusion-exclusion directly.
    for size in range(min(depth, N) + 1):
        for sites in combinations(range(N), size):
            for signs in product((0, 1), repeat=size):
                positive = {site for site, sign in zip(sites, signs) if sign}
                negative = tuple(site for site, sign in zip(sites, signs) if not sign)
                yield terms((positive.union(subset), (-1) ** k)
                            for k in range(len(negative) + 1)
                            for subset in combinations(negative, k))


def multiplied(left, right):
    return terms((a.union(b), x*y) for a, x in left.items() for b, y in right.items())


def signed_equation(coefficients):
    return terms((sites, coefficient * factor)
                 for i, coefficient in enumerate(coefficients)
                 for sites, factor in [((2*i,), 1), ((2*i, 2*i+1), -2)]
                 if coefficient)


def rows(degree):
    moments = [frozenset(s) for size in range(degree+1) for s in combinations(range(N), size)]
    equations = [signed_equation([-1,2,1,0,-4,0]), signed_equation([-2,-1,0,1,0,-4])]
    energy = [((2*i,), 1) for i in range(4)]
    inequalities = [terms(energy + [((), -1)]), terms([(s, -c) for s,c in energy] + [((),3)])]
    eqrows = [{frozenset(): 1}]
    for c in literal_polys(degree-2):
        eqrows.extend(multiplied(c, e) for e in equations)
    posrows = list(literal_polys(degree))
    for c in literal_polys(degree-1):
        posrows.extend(multiplied(c, g) for g in inequalities)
    return moments, eqrows, posrows


def verify_record(record):
    degree = record['degree']
    moments, equalities, positive = rows(degree)
    assert len(moments) == record['moments']
    assert len(equalities) == record['equalities']
    assert len(positive) == record['inequalities']
    cert = {int(i): F(v) for i,v in record['certificate'].items()}
    if record['status'] == 'exact_feasible_pseudomoments':
        assert record['moment_masks'] == [sum(1<<i for i in s) for s in moments]
        values = {s: cert.get(i,F(0)) for i,s in enumerate(moments)}
        evaluate = lambda row: sum((F(c)*values[s] for s,c in row.items()),F(0))
        assert all(evaluate(row) == int(i==0) for i,row in enumerate(equalities))
        slacks = [evaluate(row) for row in positive]
        assert min(slacks) >= 0
        detail = {'minimum_positive_slack': str(min(slacks)), 'positive_slack_rows': sum(v>0 for v in slacks)}
    else:
        assert record['status'] == 'exact_farkas_refutation'
        assert all(cert.get(i,F(0)) >= 0 for i in range(len(positive)))
        assert cert.get(len(positive), F(0)) == -1
        total = {}
        # Stored A rows negate positive polynomials, and E rows retain sign.
        for i,row in enumerate(positive + equalities):
            coefficient = cert.get(i,F(0)) * (-1 if i < len(positive) else 1)
            for s,c in row.items():
                total[s] = total.get(s,F(0)) + coefficient*c
        assert all(value == 0 for value in total.values())
        detail = {'polynomial_identity_zero': True, 'normalization_multiplier': '-1'}
    assert max(cert, default=-1) < (len(moments) if 'pseudomoments' in record['status'] else len(positive)+len(equalities))
    return {'degree':degree, 'status':record['status'], 'independently_verified':True,
            'moments':len(moments), 'equalities':len(equalities), 'inequalities':len(positive),
            'certificate_nonzeros':len(cert),
            'max_numerator_bits':max(abs(v.numerator).bit_length() for v in cert.values()),
            'max_denominator_bits':max(v.denominator.bit_length() for v in cert.values()), **detail}


def physical_check(saved):
    shell=[]
    feasible_cap=[]
    for x0,x1,y0,y1 in product(range(-2,3),repeat=4):
        energy=x0*x0+x1*x1+y0*y0+y1*y1
        if 0<energy<=4:
            numerator=(y0-x0+2*x1,y1-2*x0-x1)
            if all(v%4==0 for v in numerator):
                shell.append((energy,(x0,x1,y0,y1)))
                if energy<=3:
                    feasible_cap.append((x0,x1,y0,y1))
    assert not feasible_cap
    assert min(e for e,_ in shell)==4
    actual=sorted(w for e,w in shell if e==4)
    assert actual==sorted(tuple(w) for w in saved['signed_shell'])
    # Independently check all Boolean assignments against the intended bounded integer system.
    boolean_solutions=[]
    for bits in product((0,1),repeat=N):
        values=[bits[2*i]*(1-2*bits[2*i+1]) for i in range(6)]
        x0,x1,y0,y1,k0,k1=values
        energy=sum(bits[2*i] for i in range(4))
        equations=(y0-x0+2*x1-4*k0, y1-2*x0-x1-4*k1)
        if 1<=energy<=3 and equations==(0,0):
            boolean_solutions.append(bits)
    assert not boolean_solutions
    return {'minimum':4, 'minimum_vectors':len(actual), 'physical_cap_solutions':0,
            'boolean_assignments_checked':2**N,'boolean_cap_solutions':0}


if __name__=='__main__':
    path=HERE/'results.json'
    saved=json.loads(path.read_text())
    output={'artifact_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'method':'Independent inclusion-exclusion rows with exact rational arithmetic; no original builder or numerical LP.',
            'physical':physical_check(saved),
            'records':[verify_record(record) for record in saved['records']]}
    (HERE/'independent_results.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))
