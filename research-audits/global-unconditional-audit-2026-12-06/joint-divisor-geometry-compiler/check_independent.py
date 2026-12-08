"""Independent exact verifier; never imports producer arithmetic."""
from fractions import Fraction as F
from pathlib import Path
import copy
import hashlib
import itertools
import json
import math
import os
import sys
import tempfile
import time

sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic(path, value):
    path = Path(path)
    fd, name = tempfile.mkstemp(prefix=path.name + ".tmp.", dir=path.parent)
    with os.fdopen(fd, "w") as f:
        json.dump(value, f, sort_keys=True, indent=2)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.link(name, path)
    os.unlink(name)


def mat(a):
    return [[F(x) for x in row] for row in a]


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return [list(row) for row in zip(*a)]


def mm(a, b):
    bt = tr(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def mv(a, x):
    return [sum(v*w for v, w in zip(row, x)) for row in a]


def invdet(a):
    n = len(a)
    z = [list(row) + unit for row, unit in zip(mat(a), eye(n))]
    determinant = F(1)
    for j in range(n):
        p = next(i for i in range(j, n) if z[i][j])
        if p != j:
            z[p], z[j] = z[j], z[p]
            determinant = -determinant
        v = z[j][j]
        determinant *= v
        z[j] = [x/v for x in z[j]]
        for i in range(n):
            if i != j and z[i][j]:
                v = z[i][j]
                z[i] = [x-v*y for x, y in zip(z[i], z[j])]
    return [row[n:] for row in z], determinant


def positive(a):
    z = mat(a)
    assert z == tr(z)
    pivots = []
    for k in range(len(z)):
        assert z[k][k] > 0
        pivots.append(z[k][k])
        for i in range(k+1, len(z)):
            for j in range(i, len(z)):
                z[i][j] -= z[i][k]*z[k][j]/z[k][k]
                z[j][i] = z[i][j]
    return pivots


def energy(g, x):
    return sum(v*w for v, w in zip(x, mv(g, x)))


def ga(z):
    return (F(z[0]), F(z[1]))


ZERO = (F(0), F(0))
ONE = (F(1), F(0))
I = (F(0), F(1))


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[0], -a[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def conj(a):
    return a[0], -a[1]


def scale(a, c):
    return a[0]*c, a[1]*c


def norm(a):
    return a[0]*a[0]+a[1]*a[1]


def divide(a, b):
    return scale(mul(a, conj(b)), 1/norm(b))


def power(a, n):
    out = ONE
    while n:
        if n & 1:
            out = mul(out, a)
        a = mul(a, a)
        n >>= 1
    return out


def gsum(seq):
    out = ZERO
    for z in seq:
        out = add(out, z)
    return out


def poly_mul(a, b):
    c = [ZERO for _ in range(len(a)+len(b)-1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] = add(c[i+j], mul(x, y))
    return c


def field_mul(a, b):
    n = len(a)
    assert len(b) == n
    p = poly_mul(a, b) + [ZERO]
    for j in range(len(p)-1, n-1, -1):
        p[j-n] = add(p[j-n], mul(I, p[j]))
    return p[:n]


def quadratic_norm(a):
    """Successive E_m/E_(m/2) quadratic norms, not determinants."""
    a = list(a)
    while len(a) > 1:
        e, o = a[::2], a[1::2]
        ee, oo = field_mul(e, e), field_mul(o, o)
        shifted = [mul(I, oo[-1])] + oo[:-1]
        a = [add(x, neg(y)) for x, y in zip(ee, shifted)]
    return a[0]


def nearest(q):
    return (q.numerator*2 + q.denominator)//(2*q.denominator)


def gaussian_gcd(values):
    g = ZERO
    for value in values:
        a, b = g, value
        while b != ZERO:
            q = divide(a, b)
            q = (F(nearest(q[0])), F(nearest(q[1])))
            a, b = b, add(a, neg(mul(q, b)))
        g = a
    return g


FACTORS = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE),
           (ONE, neg(I)), (ONE, (F(1), F(-1))),
           ((F(1), F(1)), ONE)]


def binary_f():
    out = [ONE]
    for a, b in FACTORS:
        out = poly_mul(out, [b, a])
    return out


def diagonal_kernel():
    """Coefficients indexed by x-power; diagonal coordinates w,y."""
    c = (F(1, 2), F(-1, 2))
    transforms = [[scale(power(neg(c), a-k), F(math.comb(a, k)))
                   if k <= a else ZERO for k in range(7)] for a in range(7)]
    return [[gsum(scale(mul(transforms[a][k], conj(transforms[b][k])),
                        F(1, math.comb(6, k)*2**k)) for k in range(7))
             for b in range(7)] for a in range(7)]


def shift(n):
    s = [[F(0) for _ in range(n)] for _ in range(n)]
    for j in range(n-1):
        s[j+1][j] = F(1)
    s[0][-1] = F(-1)
    return s


def mpow(a, k):
    z = eye(len(a))
    while k:
        if k & 1:
            z = mm(z, a)
        a = mm(a, a)
        k >>= 1
    return z


def blockdiag(a, b):
    return [row+[F(0)]*len(b) for row in a] + [[F(0)]*len(a)+row for row in b]


def gaussian_action(a, n):
    t = mpow(shift(n), n//2)
    return [[a[0]*(i == j)+a[1]*t[i][j] for j in range(n)] for i in range(n)]


def expected_gram(m, height):
    n = 2*m
    t = gaussian_action(I, n)
    out = [[F(0) for _ in range(2*n)] for _ in range(2*n)]
    for i in range(n):
        out[i][i] = 2*height
        out[n+i][n+i] = 2*height+1
        for j in range(n):
            out[i][n+j] = height*((i == j)-t[i][j])
            out[n+j][i] = out[i][n+j]
    return out


def quotient_product(a, b):
    u, v = a % 2, a//2
    x, y = b % 2, b//2
    return (u*x) % 2 + 2*((u*y+v*x) % 2)


def factor_values(x, y, second=False):
    if second:
        return [((int(a[0]+a[1]) % 2)*x) ^ ((int(b[0]+b[1]) % 2)*y)
                for a, b in FACTORS]
    return [(int(a[0]+a[1])*x + int(b[0]+b[1])*y) % 2 for a, b in FACTORS]


def first_layer_schedule():
    points = list(itertools.product(range(2), repeat=2))
    tests = []
    for size in (1, 2, 3):
        for subset in itertools.combinations(range(6), size):
            values = [math.prod(factor_values(x, y)[j] for j in subset) for x, y in points]
            tests.append((list(subset), values, not any(values)))
    triples = [tuple(s) for s, _, passed in tests if len(s) == 3 and passed]
    partitions = []
    for t in triples:
        c = tuple(i for i in range(6) if i not in t)
        if t < c and c in triples:
            partitions.append([list(t), list(c)])
    return points, tests, partitions


def valuation(z):
    assert z != ZERO and all(c.denominator == 1 for c in z)
    v = 0
    while True:
        w = divide(z, (F(1), F(-1)))
        if any(c.denominator != 1 for c in w):
            return v
        z = w
        v += 1


def calibration(m):
    x = [ONE, neg(ONE)] + [ZERO]*(m-2)
    y = [ONE]+[ZERO]*(m-1)
    elements = [[add(mul(a, u), mul(b, v)) for u, v in zip(x, y)] for a, b in FACTORS]
    values = [quadratic_norm(z) for z in elements]
    total = ONE
    for value in values:
        total = mul(total, value)
    return elements, values, total


def kernel_pair(k, coefficients):
    return gsum(mul(mul(coefficients[a], conj(coefficients[b])), k[a][b])
                for a in range(len(coefficients)) for b in range(len(coefficients)))


def complete_small_box(g, bound):
    inverse, _ = invdet(g)
    assert len(g) == 8
    assert all(bound*inverse[j][j] < 2 for j in range(8))
    assert all(v.denominator == 1 for row in g for v in row)
    integer_gram = [[int(v) for v in row] for row in g]
    minimum, minima, ball, words = None, 0, 0, 0
    for word in itertools.product((-1, 0, 1), repeat=8):
        words += 1
        q = sum(word[i]*word[j]*integer_gram[i][j]
                for i in range(8) if word[i] for j in range(8) if word[j])
        ball += q <= bound
        if any(word):
            if minimum is None or q < minimum:
                minimum, minima = q, 1
            elif q == minimum:
                minima += 1
    assert words == 6561
    return {"words": words, "ball_words": ball, "minimum": str(minimum), "signed_minima": minima,
            "inverse_coordinate_bounds": [str(bound*inverse[j][j]) for j in range(8)]}


def check_norm_transcript(element, rec):
    m = len(element)
    basis = [[ONE if i == j else ZERO for i in range(m)] for j in range(m)]
    z = tr([field_mul(element, column) for column in basis])
    records = rec['determinant_transcript']
    assert len(records) == m
    updates = 0
    for j, record in enumerate(records):
        p = next(k for k in range(j, m) if z[k][j] != ZERO)
        assert record['column'] == j and record['pivot_row'] == p
        z[j], z[p] = z[p], z[j]
        assert ga(record['pivot']) == z[j][j]
        for i in range(j+1, m):
            multiplier = divide(z[i][j], z[j][j])
            for k in range(j+1, m):
                z[i][k] = add(z[i][k], neg(mul(multiplier, z[j][k])))
                updates += 1
            z[i][j] = ZERO
    assert rec['updates'] == updates
    return updates


def check_coefficient_transcript(coefficients, rec):
    cursor, a = 0, ZERO
    steps = rec['gcd_transcript']
    for j, value in enumerate(coefficients):
        b = value
        while b != ZERO:
            step = steps[cursor]
            cursor += 1
            assert step['coefficient'] == j and ga(step['a']) == a and ga(step['b']) == b
            q, r = ga(step['q']), ga(step['r'])
            assert all(x.denominator == 1 for x in q+r)
            assert add(mul(q, b), r) == a and 2*norm(r) <= norm(b)
            a, b = b, r
        if norm(a) == 1:
            break
    assert cursor == len(steps) and ga(rec['gcd']) == a and norm(a) == 1
    assert norm(gaussian_gcd(coefficients)) == 1
    return cursor


def verify_case(envelope, expected, reference=False):
    assert envelope['input'] == expected
    inp, r = envelope['input'], envelope['result']
    digest = hashlib.sha256(json.dumps(inp, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    assert r['input_sha256'] == digest and r['id'] == inp['id']
    g, j = mat(inp['G']), mat(inp['J'])
    d = len(g)
    assert d % 4 == 0 and len(j) == d and all(len(row) == d for row in g+j)
    assert all(type(x) is int for row in inp['G']+inp['J'] for x in row)
    n, m = d//2, d//4
    assert m >= 2 and not (m & (m-1))
    assert (r['dimension'], r['n'], r['m']) == (d, n, m)
    assert positive(g) == [F(x) for x in r['validation']['positive_pivots']]
    assert mpow(j, n) == [[-x for x in row] for row in eye(d)]
    assert mm(tr(j), mm(g, j)) == g
    assert r['validation']['marking_power_minus_identity'] is True
    assert r['validation']['marking_isometry'] is True
    best_index = min(range(d), key=lambda k: (g[k][k], k))
    incumbent = [int(k == best_index) for k in range(d)]
    cap = g[best_index][best_index]
    assert r['incumbent']['word'] == incumbent and F(r['incumbent']['energy']) == cap
    assert energy(g, incumbent) == cap
    content = math.gcd(*(int(g[i][i]) for i in range(d)),
                       *(int(2*g[i][k]) for i in range(d) for k in range(i)))
    assert F(r['energy_content']) == content
    height = int(g[0][0])//2
    recognized = (height > 0 and g[0][0] == 2*height and
                  g == expected_gram(m, height) and j == blockdiag(shift(n), shift(n)))
    assert r['recognized'] is recognized
    if not recognized:
        assert r['status'] == 'UNKNOWN' and r['counters'] == {}
        assert 'minimum' not in r and 'kernel' not in r
        return {'id': inp['id'], 'status': 'UNKNOWN', 'recognized': False,
                'validated_upper_bound': str(cap)}
    assert F(r['M']) == height and F(r['cap']) == cap == 2*height
    assert [(ga(a), ga(b)) for a, b in r['factors']] == FACTORS
    points, tests, partitions = first_layer_schedule()
    fl = r['first_layer']
    assert fl['pairs'] == [list(p) for p in points]
    assert fl['factor_values'] == [factor_values(x, y) for x, y in points]
    assert len(fl['tests']) == len(tests) == 41
    for given, (subset, values, passed) in zip(fl['tests'], tests):
        assert given == {'indices': subset, 'values': values, 'eligible': passed}
    triples = [s for s, _, ok in tests if len(s) == 3 and ok]
    assert len(triples) == 8 and len(partitions) == 4
    assert fl['eligible_triples'] == triples and fl['partitions'] == partitions
    assert fl['selected'] == partitions[0]
    sl = r['second_layer']
    assert ga(sl['divisor']) == (F(2), F(0))
    assert ga(sl['tensor_divisor']) == power((F(1), F(-1)), 2)
    assert len(sl['rows']) == 16
    for row, (x, y) in zip(sl['rows'], itertools.product(range(4), repeat=2)):
        values = factor_values(x, y, True)
        # The four actual field representatives are a+b*pi, pi=1-zeta.
        xr = [(F(x % 2 + x//2), F(0)), (F(-(x//2)), F(0))]+[ZERO]*(m-2)
        yr = [(F(y % 2 + y//2), F(0)), (F(-(y//2)), F(0))]+[ZERO]*(m-2)
        actual_residues = []
        for a, b in FACTORS:
            element = [add(mul(a, u), mul(b, v)) for u, v in zip(xr, yr)]
            nz = quadratic_norm(element)
            assert all(c.denominator == 1 for c in nz)
            # i=1-rho, so a+b*i=(a+b)+b*rho modulo rho^2=(2).
            actual_residues.append(int(nz[0]+nz[1]) % 2 + 2*(int(nz[1]) % 2))
        assert actual_residues == values
        v = 1
        for value in values:
            v = quotient_product(v, value)
        assert row == {'x': x, 'y': y, 'factor_values': values, 'product': v}
        assert v == 0
    elements, norms, norm_total = calibration(m)
    cal = r['calibration']
    assert [ga(z) for z in cal['x']] == [ONE, neg(ONE)]+[ZERO]*(m-2)
    assert [ga(z) for z in cal['y']] == [ONE]+[ZERO]*(m-1)
    assert len(cal['factors']) == 6
    updates = 0
    for given, element, z in zip(cal['factors'], elements, norms):
        assert [ga(v) for v in given['element']] == element
        assert ga(given['norm']) == z and given['rho_valuation'] == valuation(z)
        updates += check_norm_transcript(element, given)
    assert ga(cal['product_norm']) == norm_total and valuation(norm_total) == cal['product_valuation'] == 2
    assert cal['division_by_four_valid'] is False
    assert any(x.denominator != 1 for x in scale(norm_total, F(1, 4)))
    tv = []
    for subset in partitions[0]:
        z = ONE
        for k in subset:
            z = mul(z, norms[k])
        tv.append(z)
    assert [ga(z) for z in cal['selected_triple_norms']] == tv
    assert cal['selected_triple_valuations'] == [valuation(z) for z in tv] == [1, 1]
    coefficients = binary_f()
    restricted = [ONE]
    for _ in range(m):
        restricted = poly_mul(restricted, coefficients)
    cf = r['coefficient']
    assert [ga(z) for z in cf['base']] == coefficients
    assert [ga(z) for z in cf['restriction']] == restricted
    assert cf['primitive'] is True
    gcd_divisions = check_coefficient_transcript(restricted, cf)
    kernel = diagonal_kernel()
    kr = r['kernel']
    assert kr['degree'] == 6
    assert [[ga(z) for z in row] for row in kr['gram']] == kernel
    covariance = [[ONE, (F(-1, 2), F(1, 2))], [(F(-1, 2), F(-1, 2)), ONE]]
    assert [[ga(z) for z in row] for row in kr['covariance']] == covariance
    pairing = kernel_pair(kernel, coefficients)
    assert pairing == (F(1, 48), F(0)) and F(kr['local_pairing']) == pairing[0]
    raw = pairing[0]**m * (cap/height)**(6*m)
    divided = raw/4
    assert F(kr['raw_score']) == raw and F(kr['divided_score']) == divided
    assert F(kr['scale_squared']) == F(1, 4) and kr['passed'] is (divided < 1)
    assert raw > 1
    children = r['children']
    assert len(children) == (6 if divided < 1 else 0)
    minima = []
    for k, child in enumerate(children):
        a, b = neg(FACTORS[k][1]), FACTORS[k][0]
        assert child['factor'] == k and [ga(z) for z in child['generator']] == [a, b]
        basis = gaussian_action(a, n)+gaussian_action(b, n)
        assert mat(child['basis']) == basis
        complement = (ZERO, ONE) if norm(a) == 1 else (ONE, ZERO)
        tail = gaussian_action(complement[0], n)+gaussian_action(complement[1], n)
        completion = [x+y for x, y in zip(basis, tail)]
        assert mat(child['completion']) == completion
        _, determinant = invdet(completion)
        assert abs(determinant) == 1 and F(child['completion_determinant']) == determinant
        assert mm(j, basis) == mm(basis, shift(n)) and mat(child['action']) == shift(n)
        cg = mm(tr(basis), mm(g, basis))
        scalar = cg[0][0]
        assert cg == [[scalar*(i == j) for j in range(n)] for i in range(n)]
        assert mat(child['gram']) == cg and F(child['minimum']) == scalar
        word = [row[0] for row in basis]
        assert [F(z) for z in child['witness']] == word and energy(g, word) == scalar
        assert add(mul(FACTORS[k][0], a), mul(FACTORS[k][1], b)) == ZERO
        minima.append(scalar)
    if divided < 1:
        assert r['status'] == 'EXACT' and F(r['minimum']) == min(minima) == cap
    else:
        assert r['status'] == 'UNKNOWN' and 'minimum' not in r
    kernel_terms = sum(min(a, b)-max(0, b-(6-a))+1 for a in range(7) for b in range(7))
    expected_counters = {'first_layer_subset_tests': 41, 'triple_tests': 20,
        'first_layer_evaluations': 164, 'triple_evaluations': 80, 'second_layer_evaluations': 16,
        'field_norm_calls': 6, 'gaussian_elimination_updates': updates, 'kernel_entries': 49,
        'kernel_terms': kernel_terms, 'kernel_pairing_terms': 49,
        'coefficient_gcd_divisions': gcd_divisions, 'restricted_coefficients': 6*m+1,
        'children': len(children)}
    assert r['counters'] == expected_counters
    output = {'id': inp['id'], 'status': r['status'], 'recognized': True,
              'validated_upper_bound': str(cap), 'kernel_pairing': str(pairing[0]),
              'divided_score': str(divided), 'children': len(children),
              'coefficient_primitive': True, 'dyadic_divisor_valuation': 2,
              'independent_recursive_norms': 102}
    if reference:
        output['physical_reference'] = complete_small_box(g, cap)
        assert F(output['physical_reference']['minimum']) == cap
    return output


def verify_inventory(folder, inventory):
    for name, item in inventory.items():
        path = folder/name
        assert path.is_file() and path.stat().st_size == item['bytes']
        assert sha(path) == item['sha256']


def main():
    started = time.perf_counter()
    folder = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT/'run'
    freeze = json.loads((ROOT/'freeze.json').read_text())
    assert freeze['status'] == 'SEALED'
    for name, expected in freeze['files'].items():
        assert sha(ROOT/name) == expected, name
    assert freeze['limits'] == {'producer_seconds': 15, 'checker_seconds': 15, 'outer_seconds': 35}
    panel = json.loads((ROOT/'panel.json').read_text())
    cases = panel['cases']
    assert len(cases) == 4
    for i, inp in enumerate(cases):
        m = (2, 4, 8, 2)[i]
        g = expected_gram(m, 2**64)
        if i == 3:
            for j in range(2*m):
                g[j][j] += 1
        assert mat(inp['G']) == g
        assert mat(inp['J']) == blockdiag(shift(2*m), shift(2*m))
    inventory_path = folder/'initial_inventory.json'
    assert inventory_path.is_file()
    verify_inventory(folder, json.loads(inventory_path.read_text()))
    records, reports, absent = [], [], []
    for i, expected in enumerate(cases):
        path = folder/f'case_{i}.json'
        if not path.exists():
            absent.append(i)
            continue
        record = json.loads(path.read_text())
        report = verify_case(record, expected, reference=(i == 0))
        report['case_index'] = i
        report['case_sha256'] = sha(path)
        records.append((i, record))
        reports.append(report)
    results_path = folder/'results.json'
    aggregate = None
    if results_path.exists():
        aggregate = json.loads(results_path.read_text())
        assert aggregate['status'] == 'COMPLETE'
        assert aggregate['panel_sha256'] == sha(ROOT/'panel.json')
        assert not absent and aggregate['cases'] == [r for _, r in records]
        assert aggregate['producer_seconds'] >= 0
    producer = json.loads((folder/'producer_process.json').read_text())
    assert producer['cap_seconds'] == 15 and producer['script'] == 'worker.py'
    complete = (not absent and aggregate is not None and producer['exit_code'] == 0
                and not producer['timed_out'] and producer['launch_or_wait_error'] is None)
    corruptions = []
    valid = next(((i, r) for i, r in records if r['result']['status'] == 'EXACT'), None)
    if valid is not None:
        i, original = valid
        altered = copy.deepcopy(original)
        altered['result']['second_layer']['divisor'] = ['4', '0']
        variants = [('invalid_value_divisor_four', altered)]
        altered = copy.deepcopy(original)
        altered['result']['kernel']['gram'][0][0] = ['999', '0']
        variants.append(('corrupt_kernel_entry', altered))
        altered = copy.deepcopy(original)
        altered['result']['children'][0]['basis'][0][0] += 1
        variants.append(('corrupt_original_child_basis', altered))
        for label, record in variants:
            try:
                verify_case(record, cases[i])
            except (AssertionError, ValueError, ZeroDivisionError, StopIteration, IndexError, KeyError):
                corruptions.append({'name': label, 'rejected': True})
            else:
                raise AssertionError('accepted corruption: '+label)
    if complete:
        assert len(corruptions) == 3
        assert [r['status'] for r in reports] == ['EXACT', 'EXACT', 'UNKNOWN', 'UNKNOWN']
    output = {'status': 'PASS' if complete else 'PARTIAL',
              'freeze_sha256': sha(ROOT/'freeze.json'), 'panel_sha256': sha(ROOT/'panel.json'),
              'results_sha256': sha(results_path) if results_path.exists() else None,
              'initial_inventory_sha256': sha(inventory_path),
              'cases': reports, 'missing_cases': absent, 'corruptions': corruptions,
              'methods': ['recursive quadratic field norms', 'diagonal-coordinate monomial contraction',
                          'exact original Gram and unimodular line completions',
                          'complete 6561-word box with inverse-Gram containment'],
              'producer_instrumentation': ['seconds', 'max_rational_bits'],
              'seconds': time.perf_counter()-started}
    atomic(folder/'independent_results.json', output)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
