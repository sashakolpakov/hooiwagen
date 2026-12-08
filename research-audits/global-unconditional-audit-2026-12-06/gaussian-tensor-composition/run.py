"""Exact geometry and archived-proof binding for Gaussian tensor composition."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter
from flint import fmpq as Q, fmpq_mat as Mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def eye(d):
    return Mat([[int(a == b) for b in range(d)] for a in range(d)])


def power(a,n):
    out = eye(a.nrows())
    while n:
        if n & 1:
            out = out*a
        a = a*a
        n //= 2
    return out


def ints(a):
    assert all(a[i,j].q == 1 for i in range(a.nrows()) for j in range(a.ncols()))
    return [[int(a[i,j].p) for j in range(a.ncols())] for i in range(a.nrows())]


def bind_dependencies():
    old = ROOT/'unitary-neighbor-theta'
    for name,digest in json.loads((old/'freeze.json').read_text()).items():
        assert sha256((old/name).read_bytes()).hexdigest() == digest,name
    theta = json.loads((old/'results.json').read_text())
    assert theta['source_sha256'] == sha256((old/'solver.py').read_bytes()).hexdigest()
    base = [c for c in theta['cases'] if (c['n'],c['p'],c['r']) == (32,193,94)]
    assert len(base) == 1
    base = base[0]
    assert base['status'] == 'complete' and base['minimum_certified']
    assert base['minimum'] == 3 and base['theta'][:4] == [1,0,0,1024]
    factor = ROOT/'gaussian-energy-certificates'
    for name,digest in json.loads((factor/'freeze.json').read_text())['sha256'].items():
        assert sha256((factor/name).read_bytes()).hexdigest() == digest,name
    check = json.loads((factor/'independent_results.json').read_text())
    assert check['status'] == 'PASS'
    assert check['artifact_sha256'] == sha256((factor/'run/results.jsonl').read_bytes()).hexdigest()
    assert check['checker_sha256'] == sha256((factor/'check_independent.py').read_bytes()).hexdigest()
    rows = {r['name']:r['result'] for r in map(json.loads,(factor/'run/results.jsonl').read_text().splitlines())}
    lower,upper = rows['main-cap17'],rows['main-boundary18']
    assert lower['input']['h'] == upper['input']['h'] == [1,4]
    assert lower['input']['Q'] == upper['input']['Q'] == 16
    assert lower['input']['cap'] == 17 and lower['complete_exclusion']
    assert lower['status'] == 'excluded' and upper['status'] == 'witness'
    assert upper['witness']['energy'] == 18
    assert upper['witness']['coordinates'] == [1,0,0,0]
    return base


def acquire_base(base):
    fixture = json.loads((ROOT/'generic-unitary-theta/main_fixtures.json').read_text())['fixtures'][0]
    n,p,r = 32,193,94
    assert fixture['name'] == 'archived_n32' and fixture['basis_denominator'] == p
    archive_path = ROOT.parent.parent/'experiments/nonfree_input.json'
    assert fixture['archive_sha256'] == sha256(archive_path.read_bytes()).hexdigest()
    archive = json.loads(archive_path.read_text())
    assert (archive['field_degree'],archive['prime'],archive['root']) == (n,p,r)
    assert archive['coefficient_basis_numerator'] == fixture['basis_numerator']
    numerator = fixture['basis_numerator']
    b = Mat([[Q(x,p) for x in row] for row in numerator])
    assert b.nrows() == b.ncols() == n and abs(b.det()) == 1
    assert pow(r,n,p) == p-1
    roots = [pow(r,2*k+1,p) for k in range(n)]
    assert len(set(roots)) == n
    distinguished = r + p*((-((r**n+1)//p)*pow(n*pow(r,n-1,p),-1,p))%p)
    assert (pow(distinguished,n,p*p)+1)%(p*p) == 0
    inverse = pow(r,-1,p)
    evaluations = 0
    for column in range(n):
        for value in roots:
            if value == inverse:
                continue
            assert sum(numerator[k][column]*pow(value,k,p) for k in range(n))%p == 0
            evaluations += 1
        assert sum(numerator[k][column]*pow(distinguished,k,p*p) for k in range(n))%(p*p) == 0
        evaluations += 1
    # These independent congruences have total index p^n in Z^n;
    # det(pB)=p^n identifies this basis with the archived canonical ideal.
    j0 = Mat([[int(i == j+1)-int(i == 0 and j == n-1)
               for j in range(n)] for i in range(n)])
    g,j = b.transpose()*b,b.inv()*j0*b
    ints(g);ints(j)
    assert g.det() == 1 and j.transpose()*g*j == g and power(j,n) == -eye(n)
    witness = base['witness']
    physical = Mat([[Q(a,witness['denominator'])] for a in witness['numerator']])
    coordinates = b.inv()*physical
    ints(coordinates)
    assert (coordinates.transpose()*g*coordinates)[0,0] == 3
    return b,g,j,j0,coordinates,evaluations


def verify_geometry(record,b,physical_j):
    n,d = 32,64
    g,j = Mat(record['gram']),Mat(record['action'])
    v = Mat([[a] for a in record['witness']])
    change = Mat(record['transport'])
    for matrix in [g,j,v,change]:
        ints(matrix)
    assert abs(change.det()) == 1
    t0 = power(physical_j,n//2)
    h0 = eye(n)+4*t0
    left = h0*b
    embedding = Mat([[b[a,c] if a<n and c<n else
                      0 if a<n else
                      left[a-n,c] if c<n else 16*b[a-n,c-n]
                      for c in range(d)] for a in range(d)])*change
    direct_action = Mat([[physical_j[a%n,c%n] if a//n == c//n else 0
                         for c in range(d)] for a in range(d)])
    assert embedding.det() != 0 and embedding.transpose()*embedding == g
    assert direct_action*embedding == embedding*j
    assert power(j,n) == -eye(d) and j.transpose()*g*j == g
    physical = embedding*v
    x,y = Mat([[physical[a,0]] for a in range(n)]),Mat([[physical[n+a,0]] for a in range(n)])
    ints(b.inv()*x)
    z = b.inv()*(y-h0*x)/16
    ints(z)
    assert (v.transpose()*g*v)[0,0] == 54
    assert (x.transpose()*x+y.transpose()*y)[0,0] == 54
    return dict(dimension=d,minimum_from_composition=54,witness_energy=54,
                original_graph_membership=True,full_conductor_action_checked=True)


def main():
    start = perf_counter()
    folder = HERE/'run'
    folder.mkdir()
    base = bind_dependencies()
    b,g,j,j0,w,evaluations = acquire_base(base)
    n,d = 32,64
    t = power(j,16)
    h = eye(n)+4*t
    off = 16*h.transpose()*g
    gram = Mat([[18*g[a,c] if a<n and c<n else
                 off[a,c-n] if a<n else
                 off[c,a-n] if c<n else 256*g[a-n,c-n]
                 for c in range(d)] for a in range(d)])
    action = Mat([[j[a%n,c%n] if a//n == c//n else 0 for c in range(d)] for a in range(d)])
    witness = Mat([[w[a,0] if a<n else 0] for a in range(d)])
    dense = eye(d)
    for c in range(1,d):
        coefficient = 2**32+3 if c == 17 else 1+(c%3)
        for a in range(d):
            dense[a,c] += coefficient*dense[a,c-1]
    records = []
    for label,change in [('original',eye(d)),('transported',dense)]:
        inv = change.inv()
        record = dict(name=label,gram=ints(change.transpose()*gram*change),
                      action=ints(inv*action*change),transport=ints(change),
                      witness=[row[0] for row in ints(inv*witness)])
        record['checks'] = verify_geometry(record,b,j0)
        records.append(record)
    corruptions = []
    for key in ['gram','action','witness']:
        bad = deepcopy(records[0])
        if key == 'witness':
            bad[key] = [0]*d
        else:
            bad[key][0][0] += 1
        rejected = False
        try:
            verify_geometry(bad,b,j0)
        except AssertionError:
            rejected = True
        assert rejected,key
        corruptions.append(dict(field=key,rejected=True))
    (folder/'inputs_and_witnesses.json').write_text(json.dumps(records,sort_keys=True)+'\n')
    result = dict(status='PASS',cases=len(records),base_minimum=3,factor_minimum=18,
                  composed_minimum=54,base_membership_evaluations=evaluations,
                  corruptions=corruptions,reruns_base_or_factor_search=False,
                  maximum_input_integer_bits=max(abs(a).bit_length() for rec in records
                      for key in ['gram','action'] for row in rec[key] for a in row),
                  worker_seconds=perf_counter()-start)
    (folder/'summary.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result,sort_keys=True))


if __name__ == '__main__':
    main()
