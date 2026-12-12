"""Independent fixed-panel polynomial/field/line checker; no solver imports."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import copy
import hashlib
import json
import re
import sys
import time

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parent


class Q2:
    def __init__(self, a=0, b=0):
        if isinstance(a, Q2):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = F(a), F(b)
    def __add__(self, other):
        o = Q2(other)
        return Q2(self.a+o.a, self.b+o.b)
    __radd__ = __add__
    def __neg__(self):
        return Q2(-self.a, -self.b)
    def __sub__(self, other):
        return self + (-Q2(other))
    def __rsub__(self, other):
        return Q2(other) - self
    def __mul__(self, other):
        o = Q2(other)
        return Q2(self.a*o.a+2*self.b*o.b, self.a*o.b+self.b*o.a)
    __rmul__ = __mul__
    def __truediv__(self, other):
        o = Q2(other)
        n = o.a*o.a-2*o.b*o.b
        assert n
        return self*Q2(o.a/n, -o.b/n)
    def __pow__(self, exponent):
        assert exponent >= 0
        ans = Q2(1)
        for _ in range(exponent):
            ans *= self
        return ans
    def __eq__(self, other):
        try:
            o = Q2(other)
            return self.a == o.a and self.b == o.b
        except (TypeError, ValueError):
            return False
    def __bool__(self):
        return bool(self.a or self.b)
    def sign(self):
        if not self.b:
            return (self.a > 0)-(self.a < 0)
        if not self.a:
            return (self.b > 0)-(self.b < 0)
        if self.a*self.b > 0:
            return (self.a > 0)-(self.a < 0)
        d = self.a*self.a-2*self.b*self.b
        return ((self.a > 0)-(self.a < 0))*((d > 0)-(d < 0))


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for a in range(n, -1, -1):
            for tail in compositions(n-a, k-1):
                yield (a,)+tail


def add(p, q):
    out = dict(p)
    for e, c in q.items():
        out[e] = out.get(e, 0)+c
        if not out[e]:
            del out[e]
    return out


def scale(p, c):
    return {e: v*c for e, v in p.items() if v*c}


def mul(p, q):
    out = {}
    for e, c in p.items():
        for f, d in q.items():
            g = tuple(a+b for a, b in zip(e, f))
            out[g] = out.get(g, 0)+c*d
    return {e: c for e, c in out.items() if c}


def power(p, n, width):
    out = {(0,)*width: F(1)}
    for _ in range(n):
        out = mul(out, p)
    return out


def var(i, n):
    return {tuple(int(j == i) for j in range(n)): F(1)}


def evaluate(p, values):
    out = 0
    for e, c in p.items():
        term = c
        for x, k in zip(values, e):
            term *= x**k
        out += term
    return out


def parse_poly(rows):
    out = {}
    for a, b, c in rows:
        assert isinstance(a, int) and isinstance(b, int) and a >= 0 and b >= 0
        e = (a, b)
        assert e not in out
        c = F(c)
        if c:
            out[e] = c
    return out


def matrix(rows):
    return [[F(x) for x in row] for row in rows]


def transpose(a):
    return list(map(list, zip(*a))) if a else []


def mm(a, b):
    assert a and b and len(a[0]) == len(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def rref(a):
    a = [row[:] for row in a]
    if not a:
        return a, []
    p = []
    for j in range(len(a[0])):
        hit = next((i for i in range(len(p), len(a)) if a[i][j]), None)
        if hit is None:
            continue
        i = len(p)
        a[i], a[hit] = a[hit], a[i]
        pivot = a[i][j]
        a[i] = [v/pivot for v in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                c = a[k][j]
                a[k] = [u-c*v for u, v in zip(a[k], a[i])]
        p.append(j)
        if len(p) == len(a):
            break
    return a, p


def rank(a):
    return len(rref(a)[1])


def determinant(a):
    a = [row[:] for row in a]
    result = F(1)
    for j in range(len(a)):
        hit = next((i for i in range(j, len(a)) if a[i][j]), None)
        if hit is None:
            return F(0)
        if hit != j:
            a[j], a[hit] = a[hit], a[j]
            result = -result
        pivot = a[j][j]
        result *= pivot
        for i in range(j+1, len(a)):
            c = a[i][j]/pivot
            a[i] = [u-c*v for u, v in zip(a[i], a[j])]
    return result


def identity(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def written_bits(value):
    if isinstance(value, dict):
        return max([0]+[written_bits(v) for v in value.values()])
    if isinstance(value, list):
        return max([0]+[written_bits(v) for v in value])
    if isinstance(value, int):
        return abs(value).bit_length()
    if isinstance(value, str) and re.fullmatch(r'-?\d+(?:/\d+)?', value):
        q = F(value)
        return max(abs(q.numerator).bit_length(), q.denominator.bit_length())
    return 0


def column_polynomial(a, b):
    x = [var(i, 8) for i in range(8)]
    # Multiplication by i is the negacyclic shift by two positions.
    iy = [scale(x[6], -1), scale(x[7], -1), x[4], x[5]]
    w = [add(add(x[i], scale(x[i+4], -a)), scale(iy[i], -b)) for i in range(4)]
    s = {}
    for z in w:
        s = add(s, mul(z, z))
    c = add(add(mul(w[0], w[1]), scale(mul(w[0], w[3]), -1)),
            add(mul(w[1], w[2]), mul(w[2], w[3])))
    return add(mul(s, s), scale(mul(c, c), -2))


def lagrange(i, variable):
    out = {(0, 0): F(1)}
    z = var(variable, 2)
    for j in range(5):
        if j != i:
            out = mul(out, scale(add(z, {(0, 0): F(-j)}), F(1, i-j)))
    return out


def prepare_panel(panel):
    assert panel['format'] == 'slope-family-selector-v1' and panel['degree'] == 4
    assert panel['grid'] == [[i, j] for i in range(5) for j in range(5)]
    mons = list(compositions(4, 8))
    assert panel['monomials'] == list(map(list, mons))
    assert matrix(panel['gram']) == identity(8)
    j4 = [[F(0) for _ in range(4)] for _ in range(4)]
    for j in range(3):
        j4[j+1][j] = F(1)
    j4[0][3] = F(-1)
    marking = [[j4[i % 4][j % 4] if i//4 == j//4 else F(0)
                for j in range(8)] for i in range(8)]
    assert matrix(panel['action']) == marking
    polys = [column_polynomial(a, b) for a, b in panel['grid']]
    cols = [[p.get(e, F(0)) for e in mons] for p in polys]
    assert matrix(panel['columns']) == cols, 'grid norm columns differ'
    c = transpose(cols)
    _, selected = rref(c)
    basis = [[row[j] for j in selected] for row in c]
    _, physical = rref(transpose(basis))
    small = [c[i] for i in physical]
    weights = [mul(lagrange(i, 0), lagrange(j, 1)) for i, j in panel['grid']]
    infinity = [lagrange(i, 0).get((4, 0), F(0)) if j == 0 else F(0)
                for i, j in panel['grid']]
    assert [x['id'] for x in panel['cases']] == [
        'mixed_relation_basis', 'empty_relation_space', 'infinity_relation']
    relation_polys = {}
    local = []
    z = [var(i, 4) for i in range(4)]
    lm = list(compositions(2, 4))
    for a, b in panel['grid']:
        u = add(add(z[0], scale(z[2], -a)), scale(z[3], b))
        v = add(add(z[1], scale(z[3], -a)), scale(z[2], -b))
        g = add(mul(u, u), mul(v, v))
        local.append([g.get(e, F(0)) for e in lm])
    flattenings, mixed_flats = [], []
    for case in panel['cases']:
        pp = []
        for row in matrix(case['relation_rows']):
            assert len(row) == 25
            p = {}
            for w, poly in zip(row, polys):
                p = add(p, scale(poly, w))
            pp.append(p)
            if case['id'] == 'mixed_relation_basis':
                flat = [[sum(w*q[i]*q[j] for w, q in zip(row, local))
                         for j in range(10)] for i in range(10)]
                flattenings.append(rank(flat))
                mixed_flats.append(flat)
        relation_polys[case['id']] = pp
    assert flattenings == [2, 2], 'mixed basis already has a pure factor'
    # Recover even/odd components from the deliberately mixed rows.
    even = [[(2*mixed_flats[0][i][j]+mixed_flats[1][i][j])/3 for j in range(10)] for i in range(10)]
    odd = [[(mixed_flats[0][i][j]-mixed_flats[1][i][j])/3 for j in range(10)] for i in range(10)]
    q2 = [(local[10][i]-2*local[5][i]+local[0][i])/2 for i in range(10)]
    w = [local[5][i]-local[0][i]-q2[i] for i in range(10)]
    v = [local[0][i]+2*q2[i] for i in range(10)]
    assert rank([v, w]) == 2
    assert even == [[v[i]*v[j]+2*w[i]*w[j] for j in range(10)] for i in range(10)]
    assert odd == [[v[i]*w[j]+w[i]*v[j] for j in range(10)] for i in range(10)]
    # A combination u*even+v*odd has coefficient pencil [[u,v],[v,2u]].
    # Its determinant 2u^2-v^2 has no nontrivial rational zero.
    return dict(monomials=mons, polys=polys, c=c, selected=selected,
                physical=physical, small=small, weights=weights,
                infinity=infinity, j4=j4, marking=marking,
                relation_polys=relation_polys, flattenings=flattenings)


def check_sample(record):
    vals = []
    for name in ('a', 'b'):
        item = record[name]
        coords = item['real_field_coordinates']
        assert coords is not None and len(coords) == 2
        z = Q2(*coords)
        minimum = list(map(F, item['minpoly']))
        expected = [F(1), -z.a] if not z.b else [F(1), -2*z.a, z.a*z.a-2*z.b*z.b]
        assert minimum == expected, 'sample minimal polynomial mismatch'
        residual = Q2(0)
        for c in minimum:
            residual = residual*z+c
        assert not residual
        lo, hi = map(F, item['interval'])
        assert lo <= hi and (z-lo).sign() >= 0 and (hi-z).sign() >= 0
        if z.b:
            other = Q2(z.a, -z.b)
            assert not ((other-lo).sign() >= 0 and (hi-other).sign() >= 0), 'root not isolated'
        vals.append(z)
    assert record['nonzero_word_excluded'] is False
    return tuple(vals)


def multiplication(slope, j4):
    ans = [[F(0) for _ in range(4)] for _ in range(4)]
    current = identity(4)
    for c in slope:
        ans = [[x+c*y for x, y in zip(row, other)] for row, other in zip(ans, current)]
        current = mm(current, j4)
    return ans


def check_line(line, ctx):
    basis = matrix(line['basis'])
    assert len(basis) == 8 and all(len(row) == 4 for row in basis)
    assert all(v.denominator == 1 for row in basis for v in row)
    assert rank(basis) == 4
    action = matrix(line['action'])
    assert all(v.denominator == 1 for row in action for v in row)
    assert mm(ctx['marking'], basis) == mm(basis, action), 'line action mismatch'
    assert matrix(line['gram']) == mm(transpose(basis), basis), 'line metric mismatch'
    if line['kind'] == 'infinity':
        assert not any(v for row in basis[4:] for v in row)
        assert abs(determinant(basis[:4])) == 1, 'infinity not saturated'
        return ('infinity',)
    assert line['kind'] == 'finite'
    slope = tuple(map(F, line['slope']))
    assert len(slope) == 4 and all(v.denominator == 1 for v in slope)
    assert basis[:4] == mm(multiplication(slope, ctx['j4']), basis[4:]), 'false slope line'
    assert abs(determinant(basis[4:])) == 1, 'finite line not saturated'
    return slope


def check_certificates(rec, equations, generators, heavy):
    assert len(rec['groebner_from_equations']) == len(generators)
    attempts = entries = 0
    for target, cert in zip(generators, rec['groebner_from_equations']):
        degree = cert['degree']
        assert isinstance(degree, int) and 0 <= degree <= 4
        multipliers = list(map(parse_poly, cert['multipliers']))
        assert len(multipliers) == len(equations)
        assert all(sum(e) <= degree for p in multipliers for e in p)
        residual = {}
        for u, v in zip(multipliers, equations):
            residual = add(residual, mul(u, v))
        assert residual == target, 'reverse ideal certificate mismatch'
        for d in range(degree+1):
            attempts += 1
            mons = [(i, j) for i in range(d+1) for j in range(d+1-i)]
            columns = [mul(e, {m: F(1)}) for e in equations for m in mons]
            exps = set(target) or {(0, 0)}
            for c in columns:
                exps.update(c or {(0, 0): F(0)})
            entries += len(exps)*len(columns)
            if heavy and d < degree:
                exps = sorted(exps)
                mat = [[c.get(e, F(0)) for c in columns] for e in exps]
                augmented = [row+[target.get(e, F(0))] for row, e in zip(mat, exps)]
                assert rank(augmented) > rank(mat), 'claimed failed degree is feasible'
    assert len(rec['equations_from_groebner']) == len(equations)
    for equation, data in zip(equations, rec['equations_from_groebner']):
        mults = list(map(parse_poly, data))
        assert len(mults) == len(generators)
        residual = {}
        for u, v in zip(mults, generators):
            residual = add(residual, mul(u, v))
        assert residual == equation, 'forward ideal certificate mismatch'
    return attempts, entries


def check_result(panel, result, ctx, heavy=True):
    info = result['prepared']
    assert info['column_rank'] == len(ctx['selected'])
    assert info['selected_columns'] == ctx['selected']
    assert info['physical_rows'] == ctx['physical']
    assert matrix(info['coordinate_matrix']) == ctx['small']
    assert result['actual_profile_acquisition'] is False
    assert len(result['cases']) == 3
    summaries = []
    for original, rec in zip(panel['cases'], result['cases']):
        assert rec['id'] == original['id']
        assert rec['status'] == 'complete_family_search' and rec['reason'] is None
        rows = matrix(original['relation_rows'])
        image = mm(ctx['small'], transpose(rows)) if rows else [[] for _ in ctx['small']]
        rr = rank(image)
        assert rec['relation_rank'] == rr
        ann = matrix(rec['annihilator'])
        assert len(ann) == len(ctx['small'])-rr and rank(ann) == len(ann)
        if rows:
            assert not any(v for row in mm(ann, image) for v in row)
        quotient = mm(ann, ctx['small'])
        assert matrix(rec['quotient']) == quotient
        equations = []
        for row in quotient:
            p = {}
            for c, w in zip(row, ctx['weights']):
                p = add(p, scale(w, c))
            equations.append(p)
        assert list(map(parse_poly, rec['equations'])) == equations, 'membership equation mismatch'
        assert all(sum(e) <= 4 for p in equations for e in p)
        generators = list(map(parse_poly, rec['groebner']))
        if rec['id'] == 'mixed_relation_basis':
            assert generators == [{(0, 1): F(1)}, {(2, 0): F(1), (0, 0): F(-2)}]
        else:
            assert generators == [{(0, 0): F(1)}]
        attempts, entries = check_certificates(rec, equations, generators, heavy)
        inf = all(sum(c*w for c, w in zip(row, ctx['infinity'])) == 0 for row in quotient)
        assert rec['infinity_pass'] == inf
        samples = [check_sample(s) for s in rec['samples']]
        assert rec['family_found'] == (bool(samples) or inf)
        for a, b in samples:
            assert all(not evaluate(e, [a, b]) for e in equations)
        if rec['id'] == 'mixed_relation_basis':
            assert len(samples) == 2 and all(a.a == 0 and b == 0 for a, b in samples)
            assert {a.b for a, _ in samples} == {F(-1), F(1)}
            assert rec['finite'] == 'nonempty' and not inf
        else:
            assert not samples and rec['finite'] == 'empty'
            assert inf == (rec['id'] == 'infinity_relation')
        keys = [check_line(line, ctx) for line in rec['lines']]
        expected = {(F(0), F(1), F(0), F(-1)), (F(0), F(-1), F(0), F(1))} if samples else ({('infinity',)} if inf else set())
        assert len(keys) == len(set(keys)) and set(keys) == expected
        counts = rec['counts']
        assert counts == dict(combination_degree_attempts=attempts,
                              combination_matrix_entries=entries,
                              membership_equations=len(equations),
                              real_samples=len(samples), line_candidates=2*len(samples))
        summaries.append(dict(id=rec['id'], relation_rank=rr,
                              equations=len(equations), samples=len(samples),
                              lines=len(keys), counts=counts, status='PASS'))
    return summaries


def in_line(point, line, ctx):
    if line['kind'] == 'infinity':
        return not any(point[4:])
    m = multiplication(list(map(F, line['slope'])), ctx['j4'])
    return all(point[i] == sum(m[i][j]*point[j+4] for j in range(4)) for i in range(4))


def check_ball(result, ctx):
    ball = [v for v in product((-1, 0, 1), repeat=8) if sum(x*x for x in v) <= 3]
    assert len(ball) == 577
    reports = []
    for rec in result['cases']:
        relations = ctx['relation_polys'][rec['id']]
        zero_set = [v for v in ball if all(evaluate(p, v) == 0 for p in relations)]
        covered = [v for v in ball if any(in_line(v, line, ctx) for line in rec['lines'])]
        family_found = bool(rec['lines'])
        if family_found:
            assert zero_set == covered, 'decoded cover differs on complete ball'
        expected = {'mixed_relation_basis': 17, 'empty_relation_space': 577,
                    'infinity_relation': 65}[rec['id']]
        assert len(zero_set) == expected
        reports.append(dict(id=rec['id'], relation_zero_words=len(zero_set),
                            decoded_words=len(covered), family_found=family_found,
                            failed_family_is_not_empty_group=not family_found,
                            status='PASS'))
    return dict(cap=3, complete_box_points=3**8, ball_words=len(ball), cases=reports)


def main():
    started = time.monotonic()
    panel_bytes = (ROOT/'panel.json').read_bytes()
    result_bytes = (ROOT/'results.json').read_bytes()
    panel = json.loads(panel_bytes)
    result = json.loads(result_bytes)
    assert result['panel_sha256'] == hashlib.sha256(panel_bytes).hexdigest()
    assert result['maximum_input_rational_bits'] == written_bits(panel)
    assert result['maximum_output_rational_bits'] == written_bits(result)
    frozen = json.loads((ROOT/'freeze.json').read_text())
    for name, digest in frozen['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    ctx = prepare_panel(panel)
    cases = check_result(panel, result, ctx)
    ball = check_ball(result, ctx)
    corruptions = []
    for kind in ('equation', 'line', 'sample'):
        changed = copy.deepcopy(result)
        rec = changed['cases'][0]
        if kind == 'equation':
            rec['equations'][0][0][2] = str(F(rec['equations'][0][0][2])+1)
        elif kind == 'line':
            rec['lines'][0]['basis'][0][0] = str(F(rec['lines'][0]['basis'][0][0])+1)
        else:
            rec['samples'][0]['a']['real_field_coordinates'][0] = '1'
        try:
            check_result(panel, changed, ctx, heavy=False)
        except AssertionError as error:
            corruptions.append(dict(kind=kind, rejected=True, reason=str(error)))
        else:
            raise AssertionError('corrupted '+kind+' accepted')
    out = dict(status='PASS', imports_solver=False, imports_sympy=False,
               column_rank=len(ctx['selected']), mixed_flattening_ranks=ctx['flattenings'],
               rational_purity_pencil_determinant='2*u^2-v^2',
               no_nonzero_rational_pure_combination=True,
               cases=cases, complete_ball=ball, corruptions=corruptions,
               seconds=time.monotonic()-started,
               panel_sha256=hashlib.sha256(panel_bytes).hexdigest(),
               results_sha256=hashlib.sha256(result_bytes).hexdigest(),
               checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    with (ROOT/'independent_results.json').open('x') as handle:
        json.dump(out, handle, indent=2)
        handle.write('\n')
    print('PASS: independent norm columns, ideal identities, roots, lines and complete ball')


if __name__ == '__main__':
    main()
