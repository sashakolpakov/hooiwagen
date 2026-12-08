"""Frozen finite compiler thinning check. All vectorized operations are integer."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import isqrt, lcm
from pathlib import Path
import json
import subprocess
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / 'experiments'))
import dyadic_graph_lift as compiler

CASES = ('prime17', 'prime193', 'two_rows')
MODULI = (2, 4)
DEPS = ('dyadic_graph_lift.py', 'deterministic_gram_lll.py', 'exact_svp.py',
        'sunit_probe.py', 'ramified_filtration.py')


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def fixtures(name):
    if name == 'two_rows':
        rows = (((F(1, 3), 0), (0, F(1, 3))),
                ((0, 0), (F(1, 5), F(-2, 5))))
        return rows, 45, 7, (-1, -1, 1, 2)
    n, p, omega = (4, 17, 2) if name == 'prime17' else (32, 193, 94)
    assert pow(omega, n, p) == p - 1
    check = tuple(F((pow(omega, -j, p) + p // 2) % p - p // 2, p)
                  for j in range(n))
    w = [0] * n
    if p == 17:
        w[0], w[1] = 2, -1
    else:
        w[0], w[3], w[13] = 1, -1, 1
    return ((check,),), p, sum(i*i for i in w), tuple(w)


def rationals(mat):
    den = lcm(*(F(z).denominator for row in mat for z in row))
    return np.array([[int(den * z) for z in row] for row in mat], dtype=np.int64), den


def center(A, m):
    return (A + m // 2) % m - m // 2


def sqrow(A):
    return (A * A).sum(axis=1)


def key(row, modulus):
    return (row % modulus).astype(np.uint8).tobytes()


def charge(counter, label, number):
    counter[label] += int(number)


def child_first(h, q):
    """Enumerate minimal centered representatives of BOTH tracks with all ties."""
    d = h.shape[0]
    cap = q*q//2
    best = cap + 1
    residues = set()
    signed_count = 0
    count = Counter()
    for odd in range(cap // 2 + 1):
        for even in range((cap - 2*odd)//4 + 1):
            if not odd + even or (q == 2 and even) or odd + even > d:
                continue
            signs = tuple(product((1, -1) if q == 4 else (1,), repeat=odd))
            for E in combinations(range(d), even):
                rest = [i for i in range(d) if i not in E]
                odd_positions = np.array(list(combinations(rest, odd)), dtype=int)
                if len(odd_positions) == 0:
                    continue
                for start in range(0, len(odd_positions), 2048):
                    positions = odd_positions[start:start + 2048]
                    for sign in signs:
                        x = np.zeros((len(positions), d), dtype=np.int64)
                        if odd:
                            x[np.arange(len(positions))[:, None], positions] = sign
                        if even:
                            x[:, E] = 2
                        e = center(x @ (h % q).T, q)
                        grades = sqrow(e) + odd + 4*even
                        charge(count, 'residues_priced', len(x))
                        charge(count, 'within_sublevel', (grades <= cap).sum())
                        integral_best = min(best, int(grades.min()))
                        if integral_best > cap:
                            continue
                        if integral_best < best:
                            residues.clear()
                            signed_count = 0
                            best = integral_best
                        for i in np.flatnonzero(grades == best):
                            word = key(x[i], q)
                            assert word not in residues
                            residues.add(word)
                            nx = odd if q == 2 else even
                            ne = int((abs(e[i]) == q // 2).sum())
                            signed_count += 1 << (nx + ne)
    assert residues and 0 < best <= cap < q*q
    rays = set()
    for b in residues:
        x = np.frombuffer(b, dtype=np.uint8).astype(np.int64)
        for k in range(q):
            rays.add(key(k*x, q))
    return sorted(rays), {'first_grade': best, 'signed_shell_count': signed_count,
                          'shell_residue_count': len(residues), 'ray_union': len(rays),
                          'multiple_insertions': len(residues)*q, **count}


def affine_x(residue, q, B, counts):
    """Full coefficient fibre inside the compiler's proved x bound, including zero."""
    d = len(residue)
    r = isqrt(B)
    sets = [tuple(z for z in range(-r, r+1) if z % q == v) for v in residue]
    if any(not a for a in sets):
        counts['empty_by_coordinate_range'] += 1
        return
    lower = [0] * (d+1)
    for i in reversed(range(d)):
        lower[i] = lower[i+1] + min(z*z for z in sets[i])
    if lower[0] > B:
        counts['empty_by_squared_lower_bound'] += 1
        return
    v = [0] * d
    def visit(i, budget):
        counts['affine_prefixes'] += 1
        if i == d:
            yield tuple(v)
            return
        for z in sets[i]:
            if z*z + lower[i+1] <= budget:
                v[i] = z
                yield from visit(i+1, budget-z*z)
            else:
                counts['affine_pruned_edges'] += 1
    yield from visit(0, B)


def parent_grade(h, x, Q):
    e = center(h @ x, Q)
    return int(x @ x + e @ e)


def reference(u, err, h, a, Q, T, B):
    """Unthinned source ball, checked against full intended completions."""
    d = len(h)
    U, ud = rationals(u)
    E, ed = rationals(err)
    X = np.asarray(list(compiler.ball(d, B)), dtype=np.int64)
    nonzero = np.any(X != 0, axis=1)
    source = np.all(X @ U.T % ud == 0, axis=1)
    Y = center(X @ h.T, Q)
    grade = sqrow(X) + sqrow(Y)
    inside = (grade <= T.numerator // T.denominator)
    assert np.array_equal(inside, source)
    selected = X[source & nonzero]
    actual = grade[source & nonzero]
    intended = a*ed*selected + selected @ E.T
    assert np.array_equal(intended, ed*Y[source & nonzero])
    mu = int(actual.min())
    truth = {tuple(map(int, row)) for row in selected[actual == mu]}
    source_values = sqrow(selected)
    assert all(sum(z*z for z in x) == source_values.min() for x in truth)
    dims = [1] * (B+1)
    nodes = dims[B]
    for _ in range(d):
        dims = [sum(dims[k-z*z] for z in range(-isqrt(k), isqrt(k)+1)) for k in range(B+1)]
        nodes += dims[B]
    assert dims[B] == len(X)
    return truth, mu, {'enumeration_prefixes': nodes, 'all_x_priced_including_zero': len(X), 'nonmember_rejects': int((~source).sum()),
                       'affordable_nonzero_words': len(selected), 'source_mu': int(source_values.min()),
                       'source_minimizers': int((source_values == source_values.min()).sum()),
                       'parent_mu': mu, 'parent_minimizers': len(truth)}


def run_single(name, q):
    started = time.monotonic()
    rows, index, B, witness = fixtures(name)
    u, err, raw_h, _, a, K, Q, T = compiler.graph_data(rows, index, B)
    assert compiler.source_index(u)[0] == index and compiler.source_member(u, witness)
    assert Q*Q > 4*T and Q % q == 0
    h = np.asarray(raw_h, dtype=np.int64)
    d = len(h)
    # Bounds also cover the denominators in source and intended completions.
    assert max(abs(int(v)) for v in h.flat) * d * max(2, isqrt(B)) < 2**53
    assert (Q//2)**2*d + B < 2**62 and K*d*max(B,2)*index < 2**62
    tc = time.monotonic()
    rays, child = child_first(h, q)
    # First-shell closure under the actual negacyclic rotations, per track.
    n = len(rows[0][0])
    rayset = set(rays)
    for b in rays:
        x = np.frombuffer(b, dtype=np.uint8).astype(np.int64).reshape(-1, n)
        rot = np.column_stack((-x[:, -1], x[:, :-1])).ravel()
        assert key(rot, q) in rayset
    th = time.monotonic()
    counts = Counter(dict.fromkeys(('fibres_with_word', 'fibres_without_word', 'affine_prefixes',
                                    'affine_pruned_edges', 'empty_by_coordinate_range',
                                    'empty_by_squared_lower_bound', 'x_priced_including_zero',
                                    'energy_rejects', 'zero_words'), 0))
    survivors = {}
    for b in rays:
        nretained = 0
        for x in affine_x(b, q, B, counts):
            counts['x_priced_including_zero'] += 1
            actual = parent_grade(h, np.asarray(x, dtype=np.int64), Q)
            if not any(x):
                counts['zero_words'] += 1
            elif actual <= T.numerator // T.denominator:
                assert x not in survivors
                survivors[x] = actual
                nretained += 1
            else:
                counts['energy_rejects'] += 1
        counts['fibres_with_word' if nretained else 'fibres_without_word'] += 1
    tl = time.monotonic()
    truth, mu, ref = reference(u, err, h, a, Q, T, B)
    hits = sorted(truth.intersection(survivors))
    assert set(hits) == {x for x in truth if key(np.array(x), q) in rayset}
    assert all(value >= mu for value in survivors.values())
    grades = Counter()
    weights = Counter()
    for x in truth:
        row = np.asarray(x)
        ex = center(h @ row, q)
        xr = center(row, q)
        grades[int(xr@xr + ex@ex)] += 1
        weights[int((row % 2).sum())] += 1
    end = time.monotonic()
    return dict(case=name, n=n, rank=len(rows), q=q, Q=Q, B=B, a=a, K=K, T=str(T),
                child=child, lifts=dict(counts), truth=ref, recovered_parent_minima=len(hits),
                affordable_survivors=len(survivors), least_survivor=min(survivors.values(), default=None),
                true_minimum_child_residue_grade=grades, true_minimum_parity_weight=weights,
                example_parent_min_x=list(min(truth)), example_hit_x=list(hits[0]) if hits else None,
                seconds=dict(compiler=tc-started, child=th-tc, lifts=tl-th, truth=end-tl, total=end-started))


def manifest():
    paths = [HERE/'check.py', HERE/'PROTOCOL.md', *(ROOT/'experiments'/p for p in DEPS),
             ROOT/'DYADIC_GRAPH_LIFT.md', ROOT/'CYCLOTOMIC_SIMILITUDE.md', ROOT/'SHORT_GALOIS_CLASS_RELATIONS.md']
    return {str(p.relative_to(ROOT)): checksum(p) for p in paths}


if __name__ == '__main__':
    command = sys.argv[1]
    if command == 'freeze':
        with (HERE/'manifest.json').open('x') as out:
            json.dump(manifest(), out, indent=2)
    elif command == 'case':
        print(json.dumps(run_single(sys.argv[2], int(sys.argv[3]))))
    elif command == 'run':
        assert json.loads((HERE/'manifest.json').read_text()) == manifest()
        results = []
        for name, q in product(CASES, MODULI):
            before = time.monotonic()
            try:
                proc = subprocess.run([sys.executable, '-B', __file__, 'case', name, str(q)],
                                      capture_output=True, text=True, timeout=60)
                row = json.loads(proc.stdout) if proc.returncode == 0 else {'error': proc.stderr[-5000:]}
            except subprocess.TimeoutExpired:
                row = {'censored': '60s process budget'}
            row.update(case=name, q=q, wall_seconds=time.monotonic()-before)
            results.append(row)
            (HERE/'results.json').write_text(json.dumps(results, indent=2))
            print(name, q, row.get('recovered_parent_minima'), row.get('error'), row.get('censored'), flush=True)
    else:
        raise ValueError(command)
