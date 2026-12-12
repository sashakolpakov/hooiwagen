"""Independent acquisition verifier. Imports no constructor or optimizer."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm, factorial, isqrt
from flint import fmpz_mat, fmpz_poly
from pathlib import Path
import copy
import hashlib
import importlib.util
import json
import sys
import time

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parent
UTILITY = ROOT.parent/'slope-family-selector'/'check_independent.py'
UTILITY_HASH = '664b2f9ed3de59c75006c1c45cbc041dafd2852e2ad2e0ece1b63f9a635ce542'
assert hashlib.sha256(UTILITY.read_bytes()).hexdigest() == UTILITY_HASH
spec = importlib.util.spec_from_file_location('frozen_independent_utilities', UTILITY)
u = importlib.util.module_from_spec(spec)
spec.loader.exec_module(u)  # Its guarded main is never invoked here.
E0 = (F(0),)*4
E1 = (F(1), F(0), F(0), F(0))


def ea(x, y):
    return tuple(a+b for a, b in zip(x, y))


def es(x, c):
    return tuple(c*a for a in x)


def em(x, y):
    ans = [F(0)]*4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            k = i+j
            ans[k % 4] += a*b*(1 if k < 4 else -1)
    return tuple(ans)


def zeta_power(k):
    k %= 8
    ans = [F(0)]*4
    ans[k % 4] = F(1 if k < 4 else -1)
    return tuple(ans)


def automorphism(x, k):
    ans = E0
    for i, c in enumerate(x):
        ans = ea(ans, es(zeta_power(i*k), c))
    return ans


def inverse(a):
    n = len(a)
    out, pivots = u.rref([row+ident for row, ident in zip(a, u.identity(n))])
    assert pivots == list(range(n))
    assert [row[:n] for row in out] == u.identity(n)
    return [row[n:] for row in out]


def matvec(a, x):
    return [sum(v*w for v, w in zip(row, x)) for row in a]


def matrix_power(a, k):
    result = u.identity(len(a))
    for _ in range(k):
        result = u.mm(result, a)
    return result


def scaled_matrix(a, c):
    return [[c*x for x in row] for row in a]


def independent_gs(g):
    n = len(g)
    mu = [[F(0)]*n for _ in range(n)]
    ds = []
    for i in range(n):
        for j in range(i):
            mu[i][j] = (g[i][j]-sum(mu[i][k]*mu[j][k]*ds[k] for k in range(j)))/ds[j]
        ds.append(g[i][i]-sum(mu[i][j]**2*ds[j] for j in range(i)))
        assert ds[-1] > 0
    return mu, ds


def norm_poly(linear):
    forms = [{tuple(int(i == j) for i in range(8)): c for j, c in enumerate(row) if c}
             for row in linear]
    s = {}
    for f in forms:
        s = u.add(s, u.mul(f, f))
    c = u.add(u.add(u.mul(forms[0], forms[1]), u.mul(forms[1], forms[2])),
              u.add(u.mul(forms[2], forms[3]), u.scale(u.mul(forms[0], forms[3]), -1)))
    return u.add(u.mul(s, s), u.scale(u.mul(c, c), -2))


def grid_columns(ci):
    j4 = [[F(0)]*4 for _ in range(4)]
    for i in range(3):
        j4[i+1][i] = F(1)
    j4[0][3] = F(-1)
    mons = list(u.compositions(4, 8))
    top, lower = ci[:4], ci[4:]
    ilower = u.mm(matrix_power(j4, 2), lower)
    columns, multipliers, raw = [], [], []
    for a in range(5):
        for b in range(5):
            linear = [[top[i][j]-a*lower[i][j]-b*ilower[i][j] for j in range(8)] for i in range(4)]
            p = norm_poly(linear)
            d = lcm(*(c.denominator for c in p.values()))
            ints = [int(d*p.get(e, 0)) for e in mons]
            content = gcd(*ints)
            assert content > 0
            columns.append([x//content for x in ints])
            multipliers.append(F(d, content))
            raw.append(p)
    return mons, columns, multipliers, raw


def ambient_quartic_kernel(gram, ci, multipliers):
    """Four-factor permanent /4!, after checking scalar covariance sparsity."""
    gi = inverse(gram)
    sigmas = (1, 3, 5, 7)
    factors = {(slot, s): [automorphism(tuple(ci[4*slot+i][j] for i in range(4)), s)
                           for j in range(8)] for slot in range(2) for s in sigmas}
    transformed = {key: [tuple(sum(gi[i][j]*row[j][k] for j in range(8)) for k in range(4))
                         for i in range(8)] for key, row in factors.items()}
    cov = {}
    for left, row in factors.items():
        for right, other in transformed.items():
            value = E0
            for x, y in zip(row, other):
                value = ea(value, em(x, y))
            cov[left, right] = value
            if (left[1]+right[1]) % 8:
                assert value == E0, 'ambient scalar covariance mismatch'
    grid = [(a, b) for a in range(5) for b in range(5)]
    canonical = [[F(0)]*25 for _ in range(25)]
    for i, (a, b) in enumerate(grid):
        alpha = (F(a), F(0), F(b), F(0))
        for j in range(i, 25):
            c, d = grid[j]
            beta = (F(c), F(0), F(d), F(0))
            value = E1
            for s in sigmas:
                t = (-s) % 8
                aa, bb = automorphism(alpha, s), automorphism(beta, t)
                entry = cov[(0, s), (0, t)]
                entry = ea(entry, es(em(bb, cov[(0, s), (1, t)]), -1))
                entry = ea(entry, es(em(aa, cov[(1, s), (0, t)]), -1))
                entry = ea(entry, em(em(aa, bb), cov[(1, s), (1, t)]))
                value = em(value, entry)
            assert value[1:] == E0[1:]
            pairing = value[0]*multipliers[i]*multipliers[j]/factorial(4)
            canonical[i][j] = canonical[j][i] = pairing
    return canonical, scaled_matrix(canonical, F(3, 32))


def check_chart(case, result):
    assert result['input'] == case and result['id'] == case['id']
    assert result['input_sha256'] == hashlib.sha256(json.dumps(case, sort_keys=True).encode()).hexdigest()
    g, j = u.matrix(case['gram']), u.matrix(case['action'])
    assert len(g) == len(j) == 8 and g == u.transpose(g)
    assert matrix_power(j, 4) == scaled_matrix(u.identity(8), -1)
    assert u.mm(u.mm(u.transpose(j), g), j) == g
    independent_gs(g)
    c, ci = u.matrix(result['chart']), u.matrix(result['chart_inverse'])
    assert u.mm(c, ci) == u.identity(8)
    powers = [matrix_power(j, k) for k in range(4)]
    first = [[p[i][0] for i in range(8)] for p in powers]
    block = u.transpose(first)
    second = next(k for k in range(1, 8) if u.rank([row+[F(i == k)] for i, row in enumerate(block)]) == 5)
    assert result['chart_second_index'] == second
    assert c == u.transpose(first+[[p[i][second] for i in range(8)] for p in powers])
    gc = u.mm(u.mm(u.transpose(c), g), c)
    assert u.matrix(result['chart_gram']) == gc
    h = [[tuple(gc[4*a][4*b+k] for k in range(4)) for b in range(2)] for a in range(2)]
    assert [[tuple(map(F, x)) for x in row] for row in result['hermitian']] == h
    hi = [[tuple(map(F, x)) for x in row] for row in result['inverse_hermitian']]
    for a in range(2):
        for b in range(2):
            value = E0
            for k in range(2):
                value = ea(value, em(h[a][k], hi[k][b]))
            assert value == (E1 if a == b else E0)
    for a in range(8):
        for b in range(8):
            value = em(em(zeta_power(a % 4), h[a//4][b//4]), zeta_power(-(b % 4)))
            assert value[0] == gc[a][b], 'Hermitian convention mismatch'
    return g, j, c, ci, second


def check_core(case, result):
    g, j, c, ci, second = check_chart(case, result)
    mons, cols, multipliers, raw = grid_columns(ci)
    assert result['monomials'] == list(map(list, mons))
    assert result['grid'] == [[a, b] for a in range(5) for b in range(5)]
    assert result['columns'] == cols, 'physical polynomial mismatch'
    assert list(map(F, result['multipliers'])) == multipliers
    canonical, kernel = ambient_quartic_kernel(g, ci, multipliers)
    assert u.matrix(result['balanced_kernel']) == kernel, 'dual norm kernel mismatch'
    full = u.matrix(u.transpose(cols))
    image = result['image']
    r = image['rank']
    assert r == u.rank(full) == 9
    physical = image['physical_rows']
    assert len(physical) == r and len(set(physical)) == r
    small = [full[i] for i in physical]
    assert u.rank(small) == r and u.matrix(image['coordinate_matrix']) == small
    hn, ut = u.matrix(image['hnf']), u.matrix(image['hnf_transform'])
    assert all(v.denominator == 1 for row in ut+hn for v in row)
    assert abs(int(fmpz_mat([[int(v) for v in row] for row in ut]).det())) == 1, 'HNF transform is not unimodular'
    assert u.mm(ut, u.transpose(small)) == hn
    nz = [i for i, row in enumerate(hn) if any(row)]
    assert image['nonzero_rows'] == nz and len(nz) == r
    lifts = u.transpose([ut[i] for i in nz])
    assert u.matrix(image['lifts']) == lifts
    zero = [ut[i] for i in range(25) if i not in nz]
    if zero:
        assert not any(v for row in u.mm(full, u.transpose(zero)) for v in row)
    assert u.matrix(image['physical_basis']) == u.mm(full, lifts)
    sg = u.mm(u.mm(u.transpose(lifts), kernel), lifts)
    assert u.matrix(result['image_gram']) == sg
    independent_gs(sg)
    ll = result['lll']
    transform = u.matrix(ll['transform'])
    assert all(v.denominator == 1 for row in transform for v in row)
    assert abs(u.determinant(transform)) == 1
    reduced = u.mm(u.mm(transform, sg), u.transpose(transform))
    assert u.matrix(ll['gram']) == reduced
    mu, ds = independent_gs(reduced)
    assert u.matrix(ll['mu']) == mu and list(map(F, ll['pivots'])) == ds
    if ll['status'] == 'complete':
        assert all(abs(mu[i][k]) <= F(1, 2) for i in range(r) for k in range(i))
        assert all(ds[i] >= (F(3, 4)-mu[i][i-1]**2)*ds[i-1] for i in range(1, r))
    else:
        assert ll['status'] == 'incomplete_step_budget'
    lc = ll['counts']
    assert lc['gs_recomputations'] == 1+lc['swaps']+lc['size_reductions']
    reduced_lifts = u.mm(lifts, u.transpose(transform))
    assert len(result['vectors']) == r
    for i, rec in enumerate(result['vectors']):
        assert rec['index'] == i
        lift = [reduced_lifts[j][i] for j in range(25)]
        assert list(map(F, rec['integer_lift'])) == lift
        assert list(map(F, rec['physical_coefficients'])) == matvec(full, lift)
        for mode, scale in (('canonical', F(32, 3)), ('circle', F(4)), ('balanced', F(1))):
            norm = scale*reduced[i][i]
            assert F(rec['norms'][mode]) == norm and norm > 0, 'false acquired norm'
            assert rec['passes'][mode] == (norm*case['cap']**4 < 1)
    for mode, record in result['modes'].items():
        indices = [i for i, v in enumerate(result['vectors']) if v['passes'][mode]]
        assert record['relation_vector_indices'] == indices and record['relation_count'] == len(indices)
        assert result['selectors'][record['selector_index']]['relation_vector_indices'] == indices
    assert result['counts'] == dict(chart_candidate_tests=second, physical_norm_expansions=25,
                                    field_kernel_norm_calls=325, hnf_calls=1, lll_calls=1,
                                    selector_calls=len(result['selectors']))
    return dict(g=g, j=j, chart=c, ci=ci, full=full, small=small, raw=raw,
                multipliers=multipliers, monomials=mons, rank=r, kernel=kernel)


def psd(a):
    a = [row[:] for row in a]
    for i in range(len(a)):
        v = a[i][i]
        if v < 0 or (v == 0 and any(a[i])):
            return False
        if v:
            row = a[i][:]
            a = [[a[j][k]-row[j]*row[k]/v for k in range(len(a))] for j in range(len(a))]
    return True


def rational_sqrt(x):
    if x < 0:
        return None
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    return F(a, b) if a*a == x.numerator and b*b == x.denominator else None


def quadratic_poly(g):
    mon = ((0, 0), (1, 0), (0, 1))
    out = {}
    for i in range(3):
        for j in range(3):
            e = tuple(x+y for x, y in zip(mon[i], mon[j]))
            out[e] = out.get(e, 0)+g[i][j]
    return {e: c for e, c in out.items() if c}


def check_sos(equation, rec):
    assert u.parse_poly(rec['original']) == equation
    if 'scale' not in rec:
        assert rec['status'] == 'unchanged' and rec['attempts'] == []
        return [equation]
    factor = F(rec['scale'])
    assert factor and factor == equation.get((4, 0), 0)
    e = u.scale(equation, 1/factor)
    assert {k: v for k, v in e.items() if sum(k) == 4} == {(4, 0): F(1), (2, 2): F(2), (0, 4): F(1)}
    av, bv = F(e.get((3, 0), 0))/2, F(e.get((0, 3), 0))/2
    assert F(rec['u']) == av and F(rec['v']) == bv
    base = u.add({(2, 0): F(1), (0, 2): F(1)}, {(1, 0): av, (0, 1): bv})
    assert all(sum(k) <= 2 for k in u.add(e, u.scale(u.mul(base, base), -1)))
    q00, q11 = e.get((2, 0), 0)-av*av, e.get((0, 2), 0)-bv*bv
    q01 = (e.get((1, 1), 0)-2*av*bv)/2
    discriminant = (q00-q11)**2+4*q01*q01
    root = rational_sqrt(discriminant)
    assert F(rec['discriminant']) == discriminant
    assert rec['rational_discriminant_square'] == (root is not None)
    candidates = [('first_diagonal', q00/2), ('second_diagonal', q11/2)]
    if root is not None:
        candidates.append(('least_eigenvalue', (q00+q11-root)/4))
    seen = set()
    candidates = [(name, w) for name, w in candidates if not (w in seen or seen.add(w))]
    accepted = None
    for i, attempt in enumerate(rec['attempts']):
        assert i < len(candidates)
        name, w = candidates[i]
        assert attempt['source'] == name and F(attempt['w']) == w
        square = u.add(base, {(0, 0): w})
        assert u.parse_poly(attempt['square']) == square
        rem = u.add(e, u.scale(u.mul(square, square), -1))
        if attempt['status'] == 'nonquadratic':
            assert any(sum(k) > 2 for k in rem)
            continue
        gr = u.matrix(attempt['residual_gram'])
        assert len(gr) == 3 and gr == u.transpose(gr)
        assert quadratic_poly(gr) == rem
        if attempt['status'] == 'not_psd':
            assert not psd(gr)
            continue
        assert attempt['status'] == 'accepted' and psd(gr)
        out, reconstructed = [square], u.mul(square, square)
        gm = [[F(0)]*3 for _ in range(3)]
        for term in attempt['terms']:
            weight, coeff = F(term['weight']), list(map(F, term['coefficients']))
            assert weight > 0 and len(coeff) == 3
            lin = {k: c for k, c in zip(((0, 0), (1, 0), (0, 1)), coeff) if c}
            out.append(lin)
            reconstructed = u.add(reconstructed, u.scale(u.mul(lin, lin), weight))
            gm = [[gm[j][k]+weight*coeff[j]*coeff[k] for k in range(3)] for j in range(3)]
        assert gm == gr and reconstructed == e, 'false SOS identity'
        assert i == len(rec['attempts'])-1
        accepted = out
    if accepted is None:
        assert len(rec['attempts']) == len(candidates) and rec['status'] == 'unchanged'
        return [equation]
    assert rec['status'] == 'real_zero_equivalent_sos'
    assert list(map(u.parse_poly, rec['replacement'])) == accepted
    return accepted


def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p


def divrem(p, q):
    p, q = trim(p), trim(q)
    assert q
    out = [F(0)]*max(0, len(p)-len(q)+1)
    while len(p) >= len(q):
        k, c = len(p)-len(q), p[-1]/q[-1]
        out[k] = c
        for j, v in enumerate(q):
            p[j+k] -= c*v
        p = trim(p)
    return trim(out), p


def pgcd(p, q):
    while q:
        p, q = q, divrem(p, q)[1]
    return [v/p[-1] for v in p] if p else []


def peval(p, x):
    value = F(0)
    for c in reversed(p):
        value = value*x+c
    return value


def sturm(p):
    p = trim(p)
    if len(p) <= 1:
        return [p]
    seq = [p, [i*p[i] for i in range(1, len(p))]]
    while seq[-1]:
        rem = divrem(seq[-2], seq[-1])[1]
        if not rem:
            break
        seq.append([-v for v in rem])
    return seq


def variations(seq, at):
    signs = []
    for p in seq:
        if at in ('-inf', '+inf'):
            v = p[-1]*(-1 if at == '-inf' and (len(p)-1) % 2 else 1)
        else:
            v = peval(p, at)
        if v:
            signs.append(1 if v > 0 else -1)
    return sum(a != b for a, b in zip(signs, signs[1:]))


def root_count(p, lo='-inf', hi='+inf'):
    if lo == hi:
        return int(peval(p, lo) == 0)
    seq = sturm(p)
    return variations(seq, lo)-variations(seq, hi)


def polynomial_factors(p):
    p = trim(p)
    den = lcm(*(v.denominator for v in p))
    _, factors = fmpz_poly([int(den*v) for v in p]).factor()
    out = []
    for factor, multiplicity in factors:
        coeff = [F(int(v)) for v in factor.coeffs()]
        out.append((tuple(v/coeff[-1] for v in coeff), int(multiplicity)))
    return out


def substitute_b(p, expression):
    out = {}
    for (i, j), c in p.items():
        out = u.add(out, u.scale(u.mul({(i, 0): F(1)}, u.power(expression, j, 2)), c))
    assert all(j == 0 for i, j in out)
    degree = max((i for i, j in out), default=-1)
    return trim([out.get((i, 0), F(0)) for i in range(degree+1)])


def interval_polynomial(p, lo, hi):
    low = high = F(0)
    for c in reversed(p):
        values = (low*lo, low*hi, high*lo, high*hi)
        low, high = min(values)+c, max(values)+c
    return low, high


def check_real_record(rec):
    p = list(reversed(list(map(F, rec['minpoly']))))
    factors = polynomial_factors(p)
    assert factors == [(tuple(p), 1)], 'sample polynomial is not irreducible monic'
    lo, hi = map(F, rec['interval'])
    assert lo <= hi and root_count(p, lo, hi) == 1
    coords = rec['real_field_coordinates']
    if coords is not None:
        assert len(coords) == 2
        z = u.Q2(*coords)
        assert not peval(p, z)
        assert (z-lo).sign() >= 0 and (hi-z).sign() >= 0
    else:
        assert len(p) > 2
        if len(p) == 3:
            disc = p[1]**2-4*p[0]
            assert rational_sqrt(disc/2) is None, 'false outside-field claim'
    return p, lo, hi


def check_samples(rec, generators):
    samples = rec.get('samples', [])
    if generators == [{(0, 0): F(1)}]:
        assert not samples and rec.get('finite') == 'empty'
        return set()
    if 'sample_polynomial' not in rec:
        assert rec['status'] == 'incomplete' and not samples
        return set()
    expression = u.parse_poly(rec['sample_b_expression'])
    assert all(j == 0 for i, j in expression)
    linear = [g for g in generators if g.get((0, 1)) and all(j == 0 or (i, j) == (0, 1) for i, j in g)]
    assert linear
    assert expression == u.scale({e: c for e, c in linear[0].items() if e != (0, 1)}, -1/linear[0][(0, 1)])
    p = []
    for g in generators:
        p = pgcd(p, substitute_b(g, expression))
    assert p and list(reversed(p)) == list(map(F, rec['sample_polynomial']))
    factors = polynomial_factors(p)
    factors_map = dict(factors)
    h = substitute_b(expression, {})
    occurrences = {}
    slopes = set()
    for sample in samples:
        pa, alo, ahi = check_real_record(sample['a'])
        pb, blo, bhi = check_real_record(sample['b'])
        assert tuple(pa) in factors_map
        composed = {}
        for i, coef in enumerate(pb):
            composed = u.add(composed, u.scale(u.power(expression, i, 2), coef))
        assert not divrem(substitute_b(composed, {}), pa)[1], 'false algebraic b sample'
        ac, bc = sample['a']['real_field_coordinates'], sample['b']['real_field_coordinates']
        if ac is not None and bc is not None:
            assert peval(h, u.Q2(*ac)) == u.Q2(*bc)
        else:
            reduced_h = divrem(h, pa)[1]
            lo, hi = alo, ahi
            for _ in range(4096):
                low, high = interval_polynomial(reduced_h, lo, hi)
                if blo <= low and high <= bhi:
                    break
                assert lo < hi
                middle = (lo+hi)/2
                if not peval(pa, middle):
                    lo = hi = middle
                elif root_count(pa, lo, middle):
                    hi = middle
                else:
                    lo = middle
            else:
                raise AssertionError('sample interval verification budget exceeded')
        excluded = ac is None or bc is None
        assert sample['nonzero_word_excluded'] == excluded
        key = (tuple(pa), alo, ahi)
        occurrences[key] = occurrences.get(key, 0)+1
        if not excluded:
            ar, br = list(map(F, ac)), list(map(F, bc))
            for sign in (1, -1):
                slopes.add((ar[0], sign*(ar[1]+br[1]), br[0], sign*(-ar[1]+br[1])))
    for factor, multiplicity in factors:
        intervals = [(lo, hi, count) for (pf, lo, hi), count in occurrences.items() if pf == factor]
        for i, (lo, hi, count) in enumerate(intervals):
            assert count <= multiplicity
            if rec['status'] == 'complete_family_search':
                assert count == multiplicity
            for l2, h2, _ in intervals[:i]:
                lower, upper = max(lo, l2), min(hi, h2)
                assert lower > upper or root_count(list(factor), lower, upper) == 0, 'duplicate root claims'
        if rec['status'] == 'complete_family_search':
            assert len(intervals) == root_count(list(factor)), 'missing real roots'
    return slopes


def check_line(line, ctx):
    c, g, j = ctx['chart'], ctx['g'], ctx['j']
    if line['kind'] == 'infinity':
        assert line['slope'] is None
        key = ('infinity',)
        w = [row[:4] for row in c]
    else:
        assert line['kind'] == 'finite'
        key = tuple(map(F, line['slope']))
        assert len(key) == 4
        mult = u.transpose([list(em(key, zeta_power(k))) for k in range(4)])
        first = u.mm([row[:4] for row in c], mult)
        w = [[first[i][k]+c[i][k+4] for k in range(4)] for i in range(8)]
    assert u.matrix(line['field_basis']) == w
    basis = u.matrix(line['basis'])
    parameter = u.matrix(line['parameter_basis'])
    assert basis == u.mm(w, parameter) and u.rank(basis) == 4
    assert all(v.denominator == 1 for row in basis for v in row)
    content = 0
    for indices in combinations(range(8), 4):
        minor = fmpz_mat([[int(v) for v in basis[i]] for i in indices])
        content = gcd(content, int(minor.det()))
        if content == 1:
            break
    assert content == 1, 'line integer basis is not saturated'
    action = u.matrix(line['action'])
    assert all(v.denominator == 1 for row in action for v in row)
    assert u.mm(j, basis) == u.mm(basis, action), 'line action mismatch'
    assert u.matrix(line['gram']) == u.mm(u.mm(u.transpose(basis), g), basis)
    denominator = lcm(*(v.denominator for row in w for v in row))
    assert F(line['denominator']) == denominator
    normal = u.matrix(line['image_hnf'])
    assert all(v.denominator == 1 for row in normal for v in row)
    assert u.mm(u.transpose(parameter), normal) == scaled_matrix(u.identity(4), denominator)
    return key


def check_selector(rec, result, ctx):
    indices = rec['relation_vector_indices']
    assert indices == sorted(set(indices))
    rows = [list(map(F, result['vectors'][i]['integer_lift'])) for i in indices]
    im = u.mm(ctx['small'], u.transpose(rows)) if rows else [[] for _ in ctx['small']]
    rr = u.rank(im)
    assert rec['relation_rank'] == rr
    ann = u.matrix(rec['annihilator'])
    assert len(ann) == ctx['rank']-rr and u.rank(ann) == len(ann)
    if rows and ann:
        assert not any(v for row in u.mm(ann, im) for v in row)
    quotient = u.mm(ann, ctx['small']) if ann else []
    assert u.matrix(rec['quotient']) == quotient
    weights, infinity_weights = [], []
    for a in range(5):
        for b in range(5):
            multiplier = ctx['multipliers'][5*a+b]
            weights.append(u.scale(u.mul(u.lagrange(a, 0), u.lagrange(b, 1)), 1/multiplier))
            infinity_weights.append(u.lagrange(a, 0).get((4, 0), F(0))/multiplier if b == 0 else F(0))
    originals = []
    for row in quotient:
        equation = {}
        for c, weight in zip(row, weights):
            equation = u.add(equation, u.scale(weight, c))
        originals.append(equation)
    assert list(map(u.parse_poly, rec['original_equations'])) == originals
    counts = rec['counts']
    assert counts['membership_equations'] == len(originals)
    if rr == ctx['rank']:
        assert rec['status'] == 'complete_nonzero_exclusion'
        assert rec['family_found'] and rec['nonzero_word_excluded']
        assert not rec['lines'] and not rec['samples']
        assert all(value == 0 for value in counts.values())
        return dict(status=rec['status'], relation_rank=rr, lines=0, samples=0)
    assert rec['status'] in ('complete_family_search', 'incomplete')
    assert len(rec['sos_preprocessing']) == len(originals)
    equations = []
    for equation, record in zip(originals, rec['sos_preprocessing']):
        equations.extend(check_sos(equation, record))
    assert list(map(u.parse_poly, rec['equations'])) == equations
    assert counts['sos_candidate_attempts'] == sum(len(r['attempts']) for r in rec['sos_preprocessing'])
    assert counts['sos_accepted'] == sum(r['status'] == 'real_zero_equivalent_sos' for r in rec['sos_preprocessing'])
    assert counts['sos_declined'] == sum(r['status'] == 'unchanged' for r in rec['sos_preprocessing'])
    generators = list(map(u.parse_poly, rec['groebner']))
    if 'groebner_from_equations' not in rec:
        assert rec['status'] == 'incomplete' and rec.get('reason')
        assert not rec.get('lines') and not rec.get('samples')
        return dict(status='incomplete', relation_rank=rr, reason=rec['reason'], checked='relations and SOS only')
    attempts, entries = u.check_certificates(rec, equations, generators, heavy=False)
    assert counts['combination_degree_attempts'] == attempts
    assert counts['combination_matrix_entries'] == entries
    # The two polynomial-ideal containments suffice; a claimed Groebner
    # label is not trusted as an oracle for real roots.
    slopes = check_samples(rec, generators)
    infinity = all(sum(v*w for v, w in zip(row, infinity_weights)) == 0 for row in quotient)
    assert rec['infinity_pass'] == infinity
    expected = set(slopes)
    if infinity:
        expected.add(('infinity',))
    actual = [check_line(line, ctx) for line in rec['lines']]
    assert len(actual) == len(set(actual)) and set(actual) == expected
    assert rec['family_found'] == (bool(rec['samples']) or infinity)
    assert rec['nonzero_word_excluded'] == any(s['nonzero_word_excluded'] for s in rec['samples'])
    assert counts['real_samples'] == len(rec['samples'])
    assert counts['line_candidates'] == 2*sum(not s['nonzero_word_excluded'] for s in rec['samples'])
    if rec['status'] == 'complete_family_search':
        assert rec['finite'] == ('nonempty' if rec['samples'] else 'empty')
        assert rec['reason'] is None
    else:
        assert rec.get('reason')
    return dict(status=rec['status'], relation_rank=rr, lines=len(actual), samples=len(rec['samples']),
                family_found=rec['family_found'], nonzero_word_excluded=rec['nonzero_word_excluded'],
                sos_accepted=counts['sos_accepted'], ideal_certificate_entries=entries)


def evaluate_poly(coefficients, monomials, word):
    return sum(c*product_value(word, exponent) for c, exponent in zip(coefficients, monomials) if c)


def product_value(word, exponent):
    out = F(1)
    for v, e in zip(word, exponent):
        if e:
            out *= v**e
    return out


def energy(g, x):
    return sum(v*w for v, w in zip(x, matvec(g, x)))


def ordinary_ball(dimension, cap):
    word = [0]*dimension
    def visit(i, left):
        if i == dimension:
            yield tuple(word)
            return
        radius = isqrt(left)
        for v in range(-radius, radius+1):
            word[i] = v
            yield from visit(i+1, left-v*v)
    yield from visit(0, cap)


def on_line(word, line, ci):
    z = matvec(ci, word)
    if line['kind'] == 'infinity':
        return not any(z[4:])
    return tuple(z[:4]) == em(tuple(map(F, line['slope'])), tuple(z[4:]))


def check_inputs(panel, provenance):
    assert panel['format'] == 'dual-gram-relation-acquisition-v1'
    cases = panel['cases']
    names = ['native-algebraic-anisotropy', 'dense-chart-transport', 'archived-dense-n4-q4', 'isotropic-decline']
    assert [c['id'] for c in cases] == names
    assert all(set(c) == {'id', 'gram', 'action', 'cap'} for c in cases)
    assert [c['cap'] for c in cases] == [1, 1, 5, 4]
    j4 = u.transpose([list(zeta_power(k+1)) for k in range(4)])
    j = [[j4[i % 4][k % 4] if i//4 == k//4 else F(0) for k in range(8)] for i in range(8)]
    sqrt2 = (F(0), F(1), F(0), F(-1))
    root = u.transpose([list(em(sqrt2, zeta_power(k))) for k in range(4)])
    c = u.identity(8)
    for i in range(4):
        for k in range(4):
            c[i][k+4] = -root[i][k]
    diagonal = [[F((2**64 if i < 4 else 1) if i == k else 0) for k in range(8)] for i in range(8)]
    g = u.mm(u.mm(u.transpose(c), diagonal), c)
    assert u.matrix(cases[0]['gram']) == g and u.matrix(cases[0]['action']) == j
    large = 2**64+13
    transport = [[F(int(i == k)+large*((-1)**k)) for k in range(8)] for i in range(8)]
    tinv = [[F(int(i == k)-large*((-1)**k)) for k in range(8)] for i in range(8)]
    assert u.mm(transport, tinv) == u.identity(8)
    assert u.matrix(provenance['transported_by']) == transport
    assert u.matrix(provenance['transport_inverse']) == tinv
    assert u.matrix(cases[1]['gram']) == u.mm(u.mm(u.transpose(transport), g), transport)
    assert u.matrix(cases[1]['action']) == u.mm(u.mm(tinv, j), transport)
    h = u.transpose([list(em((F(2), F(0), F(1), F(2)), zeta_power(k))) for k in range(4)])
    physical = [[F(int(i == k)) if i < 4 else (h[i-4][k] if k < 4 else F(4*int(i == k)))
                 for k in range(8)] for i in range(8)]
    assert u.matrix(cases[2]['gram']) == u.mm(u.transpose(physical), physical)
    assert u.matrix(cases[2]['action']) == j
    assert u.matrix(cases[3]['gram']) == u.identity(8) and u.matrix(cases[3]['action']) == j
    native = [tuple(em(sqrt2, zeta_power(k)))+zeta_power(k) for k in range(8)]
    transported = [tuple(matvec(tinv, v)) for v in native]
    assert list(map(F, provenance['anisotropy_witness'])) == list(native[0])
    assert list(map(F, provenance['transported_witness'])) == list(transported[0])
    assert all(energy(g, v) == 1 for v in native)
    assert all(energy(u.matrix(cases[1]['gram']), v) == 1 for v in transported)
    assert provenance['archived_minimum'] == 6
    assert provenance['expected_native_acquisition_rank'] == 8 and provenance['expected_isotropic_acquisition_rank'] == 0
    # Since c and transport are integral unimodular, the displayed diagonal
    # metric proves these are the COMPLETE cap-one balls, plus the origin.
    assert abs(u.determinant(c)) == abs(u.determinant(transport)) == 1
    return dict(native=native, transported=transported, graph_h=h, graph_physical=physical)


def check_physical(case, result, ctx, inputs):
    name = case['id']
    inspected = 0
    if name in ('native-algebraic-anisotropy', 'dense-chart-transport'):
        words = [(F(0),)*8]+inputs['native' if name.startswith('native') else 'transported']
        inspected = len(words)
    elif name == 'archived-dense-n4-q4':
        words = []
        for physical in ordinary_ball(8, 5):
            inspected += 1
            x, y = physical[:4], physical[4:]
            difference = [v-w for v, w in zip(y, matvec(inputs['graph_h'], x))]
            if all(v.denominator == 1 and int(v) % 4 == 0 for v in difference):
                words.append(tuple(x)+tuple(v/4 for v in difference))
        assert words == [(F(0),)*8], 'archived graph cap-five exclusion is false'
        witness = (1, 1, 1, 0, 0, 0, -1, -1)
        assert energy(ctx['g'], witness) == 6
        assert matvec(inputs['graph_physical'], witness) == [1, 1, 1, 0, -1, 0, -1, -1]
    else:
        assert name == 'isotropic-decline'
        words = list(ordinary_ball(8, 4))
        inspected = len(words)
        assert len(words) == 1713
        # Coefficient-integral nonzero quartics in I8 have 24*k_can a
        # positive integer; k_bal=(3/32)k_can >=1/256. At B=4 the
        # acceptance inequality is strict, so no relation can pass.
        assert all(F(v['norms']['balanced']) >= F(1, 256) for v in result['vectors'])
        assert all(not any(v['passes'].values()) for v in result['vectors'])
    for word in words:
        assert all(F(v).denominator == 1 for v in word) and energy(ctx['g'], word) <= case['cap']
    for rec in result['vectors']:
        if any(rec['passes'].values()):
            coeff = list(map(F, rec['physical_coefficients']))
            assert all(evaluate_poly(coeff, ctx['monomials'], word) == 0 for word in words)
    cover_checks = 0
    for selection in result['selectors']:
        if not selection.get('family_found'):
            continue  # A family miss does not exclude any physical word.
        for word in words:
            if not any(word):
                continue
            assert not selection.get('nonzero_word_excluded'), 'false physical nonzero exclusion'
            assert any(on_line(word, line, ctx['ci']) for line in selection.get('lines', [])), 'line cover omits a candidate'
            cover_checks += 1
    if name.startswith('native') and result['lll']['status'] == 'complete':
        assert result['modes']['balanced']['relation_count'] == 8, 'predicted native acquisition did not occur'
    return dict(physical_integer_points_inspected=inspected, complete_cap_ball_size=len(words),
                nonzero_candidates=sum(any(v) for v in words), actual_line_cover_checks=cover_checks)


def check_vector_record(rec, ctx, cap):
    lift = list(map(F, rec['integer_lift']))
    assert len(lift) == 25 and all(v.denominator == 1 for v in lift)
    assert list(map(F, rec['physical_coefficients'])) == matvec(ctx['full'], lift)
    norm = sum(v*w for v, w in zip(lift, matvec(ctx['kernel'], lift)))
    assert norm > 0
    for mode, scale in (('canonical', F(32, 3)), ('circle', F(4)), ('balanced', F(1))):
        assert F(rec['norms'][mode]) == scale*norm
        assert rec['passes'][mode] == (scale*norm*cap**4 < 1)


def corruption_checks(saved):
    if not saved:
        return {'status': 'not_run', 'reason': 'no completed acquisition to corrupt'}
    case, result, ctx = saved[0]
    trials = []
    bad = copy.deepcopy(result['vectors'][0])
    bad['norms']['balanced'] = str(F(bad['norms']['balanced'])+1)
    trials.append(('false_dual_norm', lambda: check_vector_record(bad, ctx, case['cap'])))
    bad_lift = copy.deepcopy(result['vectors'][0])
    bad_lift['integer_lift'][0] = str(F(bad_lift['integer_lift'][0])+1)
    trials.append(('false_integer_lift', lambda: check_vector_record(bad_lift, ctx, case['cap'])))
    choice = next(((c, r, k, s) for c, r, k in saved for s in r['selectors']
                   if s.get('sos_preprocessing') and any(t['status'] == 'real_zero_equivalent_sos' for t in s['sos_preprocessing'])), None)
    if choice:
        _, _, _, selection = choice
        original = next(s for s in selection['sos_preprocessing'] if s['status'] == 'real_zero_equivalent_sos')
        bad_sos = copy.deepcopy(original)
        accepted = next(a for a in bad_sos['attempts'] if a['status'] == 'accepted')
        if accepted['terms']:
            accepted['terms'][0]['weight'] = str(F(accepted['terms'][0]['weight'])+1)
        else:
            accepted['square'].append([0, 0, '1'])
        trials.append(('false_real_SOS_selection', lambda: check_sos(u.parse_poly(original['original']), bad_sos)))
    else:
        c, r, k = saved[0]
        selection = copy.deepcopy(r['selectors'][0])
        selection['relation_rank'] += 1
        trials.append(('false_relation_selection', lambda: check_selector(selection, r, k)))
    outcomes = []
    for name, run in trials:
        try:
            run()
        except (AssertionError, ValueError, ZeroDivisionError):
            outcomes.append(dict(corruption=name, rejected=True))
        else:
            raise AssertionError('corruption accepted: '+name)
    return outcomes


def main():
    started = time.monotonic()
    freeze = json.loads((ROOT/'freeze.json').read_text())
    for name, digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, 'frozen hash mismatch'
    raw = (ROOT/'panel.json').read_bytes()
    panel = json.loads(raw)
    provenance = json.loads((ROOT/'provenance.json').read_text())
    records = json.loads((ROOT/'run'/'results.json').read_text())
    assert records['panel_sha256'] == provenance['panel_sha256'] == hashlib.sha256(raw).hexdigest()
    inputs = check_inputs(panel, provenance)
    assert len(records['cases']) == len(panel['cases']) == 4
    summaries, saved, unavailable = [], [], []
    for index, (case, wrapper) in enumerate(zip(panel['cases'], records['cases'])):
        before = time.monotonic()
        assert wrapper['id'] == case['id'] and wrapper['index'] == index
        process, record = wrapper['process'], wrapper['record']
        assert process['cap_seconds'] == 20 and process['status'] in ('exited', 'timeout')
        if record['status'] != 'completed':
            assert process['status'] == 'timeout' or process['returncode'] != 0
            unavailable.append(case['id'])
            summaries.append(dict(id=case['id'], verification='NOT_COMPLETED', process=process, record_status=record['status']))
            continue
        assert process['status'] == 'exited' and process['returncode'] == 0
        result = record['result']
        ctx = check_core(case, result)
        selections = [check_selector(s, result, ctx) for s in result['selectors']]
        physical = check_physical(case, result, ctx, inputs)
        saved.append((case, result, ctx))
        summaries.append(dict(id=case['id'], verification='PASS', image_rank=ctx['rank'],
                              modes={name:r['relation_count'] for name,r in result['modes'].items()},
                              selectors=selections, physical=physical, lll_status=result['lll']['status'],
                              input_max_integer_bits=u.written_bits(case), result_max_rational_bits=u.written_bits(result),
                              seconds=time.monotonic()-before))
    corruptions = corruption_checks(saved)
    output = dict(verification='PASS' if not unavailable else 'PARTIAL', unavailable_cases=unavailable,
                  cases=summaries, corruption_checks=corruptions,
                  producer_instrumentation=['LLL operation counts except GS count identity', 'reported maximum intermediate bit heights', 'phase times'],
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  result_sha256=hashlib.sha256((ROOT/'run'/'results.json').read_bytes()).hexdigest(),
                  seconds=time.monotonic()-started)
    with (ROOT/'run'/'independent_results_v2.json').open('x') as stream:
        json.dump(output, stream, indent=2)
        stream.write('\n')
    print(json.dumps(dict(verification=output['verification'], seconds=output['seconds'], completed=len(saved))))
    return 0 if not unavailable else 1


if __name__ == '__main__':
    raise SystemExit(main())
