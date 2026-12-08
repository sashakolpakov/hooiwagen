"""Independent real-subfield determinants and explicit small tensor contraction.
This file deliberately imports none of the production or fixture code.
"""
from copy import deepcopy
from math import factorial, prod
import json
from flint import fmpq as Q, fmpq_mat as Mat


def shift(a, exponent):
    n = len(a)
    out = [Q(0)]*n
    for k,value in enumerate(a):
        out[(k+exponent)%n] = value * (-1 if ((k+exponent)//n)%2 else 1)
    return out


def multiply_field(a,b):
    out = [Q(0)]*len(a)
    for k,value in enumerate(b):
        for j,entry in enumerate(shift(a,k)):
            out[j] += value*entry
    return out


def check_real(a):
    n = len(a)
    assert a[n//2] == 0
    assert all(a[j] == -a[n-j] for j in range(1,n//2))


def norm_by_real_multiplication(a):
    check_real(a)
    m = len(a)//2
    columns = [a[:m]]
    for j in range(1,m):
        column = [v+w for v,w in zip(shift(a,j),shift(a,-j))]
        check_real(column)
        columns.append(column[:m])
    return Mat([[columns[j][i] for j in range(m)] for i in range(m)]).det()


def h(g,j,u,v,n):
    result = []
    for _ in range(n):
        result.append((u.transpose()*g*v)[0,0])
        v = j*v
    return result


def verify_profile(fixture,record):
    n,r = fixture['n'],fixture['rank']
    g,j = Mat(fixture['gram']),Mat(fixture['action'])
    u = Mat([[a] for a in fixture['u']])
    v = u if record['kind'] == 'self' else Mat([[a] for a in fixture['v']])
    lam = Q(record['lambda_value'])
    huv,hvu,huu,hvv = h(g,j,u,v,n),h(g,j,v,u,n),h(g,j,u,u,n),h(g,j,v,v,n)
    assert h(g,j,j*u,v,n) == shift(huv,1)
    assert h(g,j,u,j*v,n) == shift(huv,-1)
    assert hvu == [huv[0]]+[-huv[n-k] for k in range(1,n)]
    linear = [n*(a+b)/lam for a,b in zip(huv,hvu)]
    quadratic = [a/(lam*lam) for a in multiply_field(huu,hvv)]
    assert linear == list(map(Q,record['linear']))
    assert quadratic == list(map(Q,record['quadratic']))
    coefficients = list(map(Q,record['coefficients']))
    assert len(coefficients) == n+1
    for z in range(n+1):
        value = [linear[k]*z+quadratic[k]*z*z for k in range(n)]
        value[0] += n*n*r
        expected = norm_by_real_multiplication(value)
        assert expected == Q(record['evaluation_values'][z])
        assert expected == sum((a*Q(z)**k for k,a in enumerate(coefficients)),Q(0))
    answer = sum((factorial(k)*a for k,a in enumerate(coefficients)),Q(0))/factorial(n)
    assert answer == Q(record['value'])
    return n+1


def polynomial_add(a,b,scale=1):
    out = dict(a)
    for key,value in b.items():
        out[key] = out.get(key,Q(0))+scale*value
        if not out[key]:
            del out[key]
    return out


def polynomial_mul(a,b):
    out = {}
    for left,lv in a.items():
        for right,rv in b.items():
            key = tuple(x+y for x,y in zip(left,right))
            out[key] = out.get(key,Q(0))+lv*rv
    return {key:value for key,value in out.items() if value}


def quadratic_polynomial(matrix):
    d = matrix.nrows()
    out = {}
    for i in range(d):
        for j in range(i,d):
            value = matrix[i,j] if i == j else matrix[i,j]+matrix[j,i]
            if value:
                key = [0]*d
                key[i] += 1
                key[j] += 1
                out[tuple(key)] = value
    return out


def small_polynomial(g,j,shift_vector,linear_map,last_scale,n):
    d = g.nrows()
    change = Mat([[linear_map[a,b] for b in range(d)]+[last_scale*shift_vector[a,0]]
                  for a in range(d)])
    q = quadratic_polynomial(change.transpose()*g*change)
    if n == 2:
        return q
    assert n == 4
    lag = quadratic_polynomial(change.transpose()*g*j*change)
    return polynomial_add(polynomial_mul(q,q),polynomial_mul(lag,lag),-2)


def explicit_pairing(fixture,record):
    n = fixture['n']
    g,j = Mat(fixture['gram']),Mat(fixture['action'])
    d = g.nrows()
    u = Mat([[a] for a in fixture['u']])
    v = u if record['kind'] == 'self' else Mat([[a] for a in fixture['v']])
    identity = Mat([[int(a == b) for b in range(d)] for a in range(d)])
    left = small_polynomial(g,j,u,identity,Q(1),n)
    right = small_polynomial(g,j,v,g.inv(),1/Q(record['lambda_value']),n)
    value = sum((coefficient*right.get(key,Q(0))*prod(factorial(e) for e in key)
                 for key,coefficient in left.items()),Q(0))/factorial(n)
    assert value == Q(record['value']),(fixture['name'],record['kind'],str(value),record['value'])
    return len(left)+len(right)


def check_saved(folder):
    fixtures = json.loads((folder/'fixtures.json').read_text())
    by_name = {row['name']:row for row in fixtures}
    records = [json.loads(line) for line in (folder/'kernels.jsonl').read_text().splitlines()]
    assert len(fixtures) == 14 and len(records) == 42
    evaluations = expansions = monomials = 0
    values = {}
    for record in records:
        fixture = by_name[record['fixture']]
        evaluations += verify_profile(fixture,record)
        if fixture['n'] <= 4:
            monomials += explicit_pairing(fixture,record)
            expansions += 1
        key = (fixture['group'],record['kind'])
        if key in values:
            assert values[key] == record['value']
        values[key] = record['value']
    transports = 0
    for fixture in fixtures:
        if fixture['name'].endswith('-base'):
            continue
        base = by_name[fixture['group']+'-base']
        t = Mat(fixture['transport'])
        assert t.det() == 1
        assert Mat(fixture['gram']) == t.transpose()*Mat(base['gram'])*t
        assert t*Mat(fixture['action']) == Mat(base['action'])*t
        for key in ['u','v']:
            assert t*Mat([[a] for a in fixture[key]]) == Mat([[a] for a in base[key]])
        transports += 1
    corrupt = deepcopy(records[0])
    corrupt['coefficients'][0] = str(Q(corrupt['coefficients'][0])+1)
    rejected = False
    try:
        verify_profile(by_name[corrupt['fixture']],corrupt)
    except AssertionError:
        rejected = True
    assert rejected
    assert norm_by_real_multiplication([Q(0),Q(1),Q(0),Q(-1)]) == -2
    result = dict(status='PASS',real_field_determinants=evaluations,
                  explicit_tensor_pairings=expansions,explicit_polynomial_terms=monomials,
                  unimodular_transports=transports,corrupted_profile_rejected=rejected,
                  negative_norm_checked=True,imports_production_backend=False)
    (folder/'independent.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    return result
