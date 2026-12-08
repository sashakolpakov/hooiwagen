"""Exact independent normalization, absolute-bank and Gaussian-bank checks."""
from fractions import Fraction as F
from math import gcd, lcm, isqrt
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
OLD = ROOT.parent/'dual-gram-relation-acquisition'
PIN = '1e4bae6a68cf4fcb14b813ef87cc959b2253d1092e86c778bbd3a51be7e2545f'
assert hashlib.sha256((OLD/'check_independent_v2.py').read_bytes()).hexdigest() == PIN
spec = importlib.util.spec_from_file_location('pinned_exact_acquisition_checks', OLD/'check_independent_v2.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)  # No archived main or solver is invoked.
u = v.u
Z = (F(0), F(0))
ONE = (F(1), F(0))
I = (F(0), F(1))


def cp(x):
    assert len(x) == 2
    return tuple(map(F, x))


def ca(x, y):
    return x[0]+y[0], x[1]+y[1]


def cm(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def cs(x, y):
    return x[0]*y, x[1]*y


def cc(x):
    return x[0], -x[1]


def cd(x, y):
    norm = y[0]*y[0]+y[1]*y[1]
    assert norm
    return cs(cm(x, cc(y)), 1/norm)


def csum(values):
    out = Z
    for z in values:
        out = ca(out, z)
    return out


def crows(rows):
    return [[cp(x) for x in row] for row in rows]


def real_rows(rows):
    return [[z[0] for z in row]+[z[1] for z in row] for row in rows]+[
        [-z[1] for z in row]+[z[0] for z in row] for row in rows]


def crank(rows):
    rank = u.rank(real_rows(rows))
    assert rank % 2 == 0
    return rank//2


def in_span(rows, row):
    return crank(rows+[row]) == crank(rows)


def cpoly_trim(p):
    p = list(p)
    while p and p[-1] == Z:
        p.pop()
    return p


def cpoly_divrem(a, b):
    a, b = cpoly_trim(a), cpoly_trim(b)
    assert b
    q = [Z]*max(0, len(a)-len(b)+1)
    steps = 0
    while a and len(a) >= len(b):
        shift = len(a)-len(b)
        factor = cd(a[-1], b[-1])
        q[shift] = factor
        for i, value in enumerate(b):
            a[i+shift] = ca(a[i+shift], cs(cm(factor, value), -1))
        a = cpoly_trim(a)
        steps += 1
    return cpoly_trim(q), a, steps


def cpoly_gcd(a, b):
    a, b = cpoly_trim(a), cpoly_trim(b)
    steps = 0
    while b:
        _, rem, used = cpoly_divrem(a, b)
        a, b = b, rem
        steps += used
    return ([cd(x, a[-1]) for x in a] if a else []), steps


def check_lll(record, gram):
    transform = u.matrix(record['transform'])
    assert all(x.denominator == 1 for row in transform for x in row)
    assert abs(u.determinant(transform)) == 1
    reduced = u.mm(u.mm(transform, gram), u.transpose(transform))
    assert u.matrix(record['gram']) == reduced
    mu, pivots = v.independent_gs(reduced)
    assert u.matrix(record['mu']) == mu and list(map(F, record['pivots'])) == pivots
    if record['status'] == 'complete':
        n = len(gram)
        assert all(abs(mu[i][j]) <= F(1, 2) for i in range(n) for j in range(i))
        assert all(pivots[i] >= (F(3, 4)-mu[i][i-1]**2)*pivots[i-1] for i in range(1, n))
    else:
        assert record['status'] == 'incomplete_step_budget'
    count = record['counts']
    assert 0 <= count['iterations'] <= 20000
    assert count['gs_recomputations'] == 1+count['swaps']+count['size_reductions']
    return transform, reduced, pivots


def check_normalization(original, result):
    assert result['original_input'] == original
    assert result['original_input_sha256'] == hashlib.sha256(json.dumps(original, sort_keys=True).encode()).hexdigest()
    record = result['normalization']
    gram, action = u.matrix(original['gram']), u.matrix(original['action'])
    ll = dict(record, transform=record['row_transform'])
    transform, reduced, pivots = check_lll(ll, gram)
    basis, inv = u.matrix(record['column_basis']), u.matrix(record['inverse_basis'])
    assert basis == u.transpose(transform) and u.mm(basis, inv) == u.identity(8)
    assert all(x.denominator == 1 for row in basis+inv for x in row)
    new_action = u.mm(u.mm(inv, action), basis)
    assert all(x.denominator == 1 for row in new_action for x in row)
    assert u.matrix(record['action']) == new_action
    normalized = result['normalized_input']
    assert set(normalized) == {'id', 'gram', 'action', 'cap'}
    assert normalized['id'] == original['id'] and normalized['cap'] == original['cap']
    assert u.matrix(normalized['gram']) == reduced and u.matrix(normalized['action']) == new_action
    assert v.matrix_power(new_action, 4) == v.scaled_matrix(u.identity(8), -1)
    assert u.mm(u.mm(u.transpose(new_action), reduced), new_action) == reduced
    return basis, inv, normalized


def relative_columns(chart_inverse):
    """Multiply power-basis linear forms by their sigma_5 conjugates."""
    mons = list(u.compositions(2, 8))
    slots = [[tuple(chart_inverse[4*s+k][i] for k in range(4)) for i in range(8)] for s in range(2)]
    def pair(a, b):
        out = {}
        for i in range(8):
            for j in range(8):
                e = tuple(int(k == i)+int(k == j) for k in range(8))
                value = v.em(slots[a][i], v.automorphism(slots[b][j], 5))
                out[e] = v.ea(out.get(e, v.E0), value)
        return out
    n0, n2, cross, reverse = pair(0, 0), pair(1, 1), pair(0, 1), pair(1, 0)
    n1 = {e:v.es(v.ea(cross[e], reverse[e]), -1) for e in mons}
    raw, columns, multipliers = [], [], []
    for p in (n0, n1, n2):
        assert all(p[e][1] == p[e][3] == 0 for e in mons)
        coeff = [(p[e][0], p[e][2]) for e in mons]
        denominator = lcm(*(x.denominator for z in coeff for x in z))
        content = gcd(*(int(x*denominator) for z in coeff for x in z))
        assert content > 0
        multiplier = F(denominator, content)
        raw.append(coeff)
        multipliers.append(multiplier)
        columns.append([cs(z, multiplier) for z in coeff])
    return mons, raw, columns, multipliers


def quadratic_matrices(columns, monomials):
    matrices = []
    for column in columns:
        a = [[Z]*8 for _ in range(8)]
        for exponent, coefficient in zip(monomials, column):
            indices = [i for i, power in enumerate(exponent) for _ in range(power)]
            i, j = indices
            if i == j:
                a[i][j] = coefficient
            else:
                a[i][j] = a[j][i] = cs(coefficient, F(1, 2))
        matrices.append(a)
    return matrices


def ambient_relative_kernel(gram, monomials, columns):
    inverse = v.inverse(gram)
    matrices = quadratic_matrices(columns, monomials)
    right = [[[csum(cs(a[i][k], inverse[k][j]) for k in range(8)) for j in range(8)]
              for i in range(8)] for a in matrices]
    # For quadratics the canonical complex pairing is Tr(A G^-1 bar(B) G^-1).
    # Product-reference correction is 2!/4^2=1/8, independently of H.
    return [[cs(csum(cm(a[i][j], cc(b[j][i])) for i in range(8) for j in range(8)), F(1, 8))
             for b in right] for a in right]


def realify(kernel):
    n = len(kernel)
    return [[kernel[i % n][j % n][0] if (i < n) == (j < n)
             else kernel[i % n][j % n][1]*(1 if i < n else -1)
             for j in range(2*n)] for i in range(2*n)]


def check_relative(record, normalized, ctx):
    mons, raw, columns, multipliers = relative_columns(ctx['ci'])
    assert record['monomials'] == list(map(list, mons))
    assert crows(record['columns']) == columns
    assert list(map(F, record['multipliers'])) == multipliers
    flat = [[x for z in column for x in z] for column in columns]
    flat += [[x for z in column for x in cm(I, z)] for column in columns]
    assert u.rank(flat) == 6
    assert all(x.denominator == 1 for column in columns for z in column for x in z)
    kernel = ambient_relative_kernel(ctx['g'], mons, columns)
    assert crows(record['kernel']) == kernel, 'relative dual Gram mismatch'
    assert all(kernel[i][j] == cc(kernel[j][i]) for i in range(3) for j in range(3))
    matrix = realify(kernel)
    assert u.matrix(record['realified_gram']) == matrix
    v.independent_gs(matrix)
    assert record['evaluation_grid'] == [0, 1, 2]
    vandermonde = [[F(1), F(a), F(a*a)] for a in range(3)]
    assert u.matrix(record['vandermonde_inverse']) == v.inverse(vandermonde)
    evaluations = [[csum(cs(kernel[i][j], vandermonde[a][i]*vandermonde[b][j]/(multipliers[i]*multipliers[j]))
                         for i in range(3) for j in range(3)) for b in range(3)] for a in range(3)]
    assert crows(record['evaluation_kernel']) == evaluations
    transform, reduced, pivots = check_lll(record['lll'], matrix)
    assert len(record['vectors']) == 6
    relations = []
    for i, item in enumerate(record['vectors']):
        assert item['index'] == i
        coefficients = [(transform[i][j], transform[i][j+3]) for j in range(3)]
        assert list(map(cp, item['gaussian_coefficients'])) == coefficients
        physical = [csum(cm(coefficients[j], columns[j][k]) for j in range(3)) for k in range(len(mons))]
        assert list(map(cp, item['physical_coefficients'])) == physical
        norm = reduced[i][i]
        assert F(item['norm']) == norm and norm > 0
        assert item['passed'] == (norm*normalized['cap']**2 < 1)
        if item['passed']:
            relations.extend((coefficients, [cm(I, c) for c in coefficients]))
    assert crows(record['gaussian_relations_with_i']) == relations
    floor = min(pivots)*normalized['cap']**2
    assert F(record['bank_floor_times_cap_power']) == floor
    assert record['no_combination_passes'] == (floor >= 1)
    assert record['counts'] == dict(physical_coefficient_polynomials=3, relative_field_norm_calls=9,
                                   coefficient_rank=6, lll_calls=1,
                                   passing_real_rows=sum(x['passed'] for x in record['vectors']),
                                   certified_gaussian_rows_with_i=len(relations))
    readout = check_readout(record['readout'], relations, multipliers, ctx)
    return dict(monomials=mons, columns=columns, kernel=kernel, realified=matrix,
                relations=relations, multipliers=multipliers, readout=readout)


def gaussian_square_root(z):
    modulus = v.rational_sqrt(z[0]*z[0]+z[1]*z[1])
    if modulus is None:
        return None
    real = v.rational_sqrt((modulus+z[0])/2)
    imag = v.rational_sqrt((modulus-z[0])/2)
    if real is None or imag is None:
        return None
    if z[1] < 0:
        imag = -imag
    answer = (real, imag)
    assert cm(answer, answer) == z
    return answer


def embedded(z):
    return z[0], F(0), z[1], F(0)


def all_field_roots(polynomial, evidence):
    p = cpoly_trim(polynomial)
    assert len(p) in (2, 3)
    assert evidence['degree'] == len(p)-1
    if len(p) == 2:
        assert set(evidence) == {'degree'}
        return {embedded(cd(cs(p[0], -1), p[1]))}
    discriminant = ca(cm(p[1], p[1]), cs(cm(p[0], p[2]), -4))
    assert cp(evidence['discriminant']) == discriminant
    root = gaussian_square_root(discriminant)
    if root is not None:
        assert evidence['square_kind'] == 'gaussian'
        lift = embedded(root)
    else:
        root = gaussian_square_root(cd(discriminant, I))
        if root is None:
            assert evidence['square_kind'] == 'outside_field'
            return set()
        assert evidence['square_kind'] == 'zeta_times_gaussian'
        lift = F(0), root[0], F(0), root[1]
    assert cp(evidence['gaussian_square_root']) == root
    assert tuple(map(F, evidence['field_square_root'])) == lift
    assert v.em(lift, lift) == embedded(discriminant)
    denominator = cs(p[2], 2)
    center = embedded(cd(cs(p[1], -1), denominator))
    part = v.em(lift, embedded(cd(ONE, denominator)))
    roots = {v.ea(center, part), v.ea(center, v.es(part, -1))}
    for alpha in roots:
        value = v.E0
        for coef in reversed(p):
            value = v.ea(v.em(value, alpha), embedded(coef))
        assert value == v.E0
    return roots


def norm_pattern(alpha):
    sigma = v.automorphism(alpha, 5)
    product = v.em(alpha, sigma)
    trace = v.ea(alpha, sigma)
    assert product[1] == product[3] == trace[1] == trace[3] == 0
    return [(product[0], product[2]), (-trace[0], -trace[2]), ONE]


def check_readout(record, relations, multipliers, ctx):
    rank = crank(relations)
    assert record['gaussian_relation_rank'] == rank
    reduced = crows(record['relation_rref'])
    assert crank(reduced) == rank and all(in_span(relations, row) for row in reduced)
    null = crows(record['value_annihilator'])
    assert len(null) == crank(null) == 3-rank
    assert all(csum(cm(a, b) for a, b in zip(row, col)) == Z for row in relations for col in null)
    raw = [[cs(z, 1/multipliers[j]) for j, z in enumerate(row)] for row in null]
    assert crows(record['raw_polynomial_annihilator']) == raw
    counts = record['counts']
    if not raw:
        assert record['status'] == 'complete_nonzero_exclusion'
        assert record['readout_complete'] and record['nonzero_word_excluded']
        assert not record['infinity_admissible'] and not record['lines'] and not record['gcd']
        assert all(value == 0 for value in counts.values())
        return dict(status=record['status'], rank=rank, complete=True, excluded=True, lines=0)
    infinity = in_span(raw, [ONE, Z, Z])
    assert record['infinity_admissible'] == infinity
    common = []
    division_steps = 0
    assert len(record['gcd_chain']) == len(raw)
    for row, chain in zip(raw, record['gcd_chain']):
        assert list(map(cp, chain['left'])) == common and list(map(cp, chain['right'])) == row
        common, steps = cpoly_gcd(common, row)
        division_steps += steps
        assert list(map(cp, chain['gcd'])) == common
    assert list(map(cp, record['gcd'])) == common
    assert counts['gaussian_polynomial_division_steps'] == division_steps
    if len(common) == 1:
        constants_only = len(raw) == 1 and len(cpoly_trim(raw[0])) == 1
        assert record['readout_complete'] == constants_only
        assert not record['nonzero_word_excluded']
        assert all(counts[key] == 0 for key in ('field_root_candidates', 'norm_pattern_membership_tests'))
        if constants_only:
            assert infinity and record['status'] == 'complete_line_cover'
            assert len(record['lines']) == counts['line_intersections'] == 1
            assert v.check_line(record['lines'][0], ctx) == ('infinity',)
        else:
            assert record['status'] == 'unresolved_constant_gcd'
            assert not record['lines'] and counts['line_intersections'] == 0
        return dict(status=record['status'], rank=rank, complete=constants_only, excluded=False,
                    infinity_admissible=infinity, lines=len(record['lines']))
    assert not infinity and len(common) in (2, 3)
    roots = all_field_roots(common, record['root_acquisition'])
    claimed = [tuple(map(F, r['alpha'])) for r in record['root_candidates']]
    assert len(claimed) == len(set(claimed)) and set(claimed) == roots
    accepted = set()
    for item, alpha in zip(record['root_candidates'], claimed):
        pattern = norm_pattern(alpha)
        assert list(map(cp, item['norm_pattern'])) == pattern
        valid = in_span(raw, pattern)
        assert item['accepted'] == valid
        if valid:
            accepted.add(alpha)
    lines = [v.check_line(line, ctx) for line in record['lines']]
    assert len(lines) == len(set(lines)) and set(lines) == accepted
    assert counts['field_root_candidates'] == counts['norm_pattern_membership_tests'] == len(roots)
    assert counts['line_intersections'] == len(lines)
    assert record['readout_complete'] and record['nonzero_word_excluded'] == (not lines)
    assert record['status'] == ('complete_line_cover' if lines else 'complete_nonzero_exclusion')
    return dict(status=record['status'], rank=rank, complete=True, excluded=not lines,
                gcd_degree=len(common)-1, root_candidates=len(roots), lines=len(lines))


def check_original_line(original_line, normalized_line, basis, original):
    assert original_line['kind'] == normalized_line['kind']
    assert original_line['slope'] == normalized_line['slope']
    b = u.matrix(original_line['basis'])
    assert b == u.mm(basis, u.matrix(normalized_line['basis']))
    assert all(x.denominator == 1 for row in b for x in row)
    assert u.matrix(original_line['field_basis']) == u.mm(basis, u.matrix(normalized_line['field_basis']))
    action = u.matrix(original_line['action'])
    assert action == u.matrix(normalized_line['action'])
    gram = u.mm(u.mm(u.transpose(b), u.matrix(original['gram'])), b)
    assert u.matrix(original_line['gram']) == u.matrix(normalized_line['gram']) == gram
    assert u.mm(u.matrix(original['action']), b) == u.mm(b, action)
    # Saturation was checked in normalized coordinates and U is unimodular.


def physical_references(panel):
    old_panel = json.loads((OLD/'panel.json').read_text())
    old_provenance = json.loads((OLD/'provenance.json').read_text())
    assert panel['cases'] == old_panel['cases']
    data = v.check_inputs(old_panel, old_provenance)
    words = {panel['cases'][0]['id']:[(F(0),)*8]+data['native'],
             panel['cases'][1]['id']:[(F(0),)*8]+data['transported']}
    counts = {panel['cases'][0]['id']:9, panel['cases'][1]['id']:9}
    graph = []
    inspected = 0
    for x in v.ordinary_ball(8, 5):
        inspected += 1
        difference = [F(a)-b for a,b in zip(x[4:], v.matvec(data['graph_h'], x[:4]))]
        if all(a.denominator == 1 and int(a) % 4 == 0 for a in difference):
            graph.append(tuple(map(F, x[:4]))+tuple(a/4 for a in difference))
    assert graph == [(F(0),)*8]
    witness = (1, 1, 1, 0, 0, 0, -1, -1)
    assert v.energy(u.matrix(panel['cases'][2]['gram']), witness) == 6
    words[panel['cases'][2]['id']] = graph
    counts[panel['cases'][2]['id']] = inspected
    isotropic = list(v.ordinary_ball(8, 4))
    assert len(isotropic) == 1713
    words[panel['cases'][3]['id']] = isotropic
    counts[panel['cases'][3]['id']] = len(isotropic)
    return words, counts


def check_complete_case(original, result, reference_words):
    basis, inv, normalized = check_normalization(original, result)
    absolute = result['absolute']['result']
    ctx = v.check_core(normalized, absolute)
    assert u.matrix(result['original_orbit_chart']) == u.mm(basis, ctx['chart'])
    absolute_selections = [v.check_selector(s, absolute, ctx) for s in absolute['selectors']]
    covers = result['absolute']['original_line_covers']
    assert len(covers) == len(absolute['selectors'])
    for i, (cover, selector) in enumerate(zip(covers, absolute['selectors'])):
        assert cover['selector_index'] == i
        assert len(cover['lines']) == len(selector.get('lines', []))
        for old_line, new_line in zip(cover['lines'], selector.get('lines', [])):
            check_original_line(old_line, new_line, basis, original)
    floor = min(map(F, absolute['lll']['pivots']))*original['cap']**4
    for mode, scale in (('canonical', F(32, 3)), ('circle', F(4)), ('balanced', F(1))):
        assert F(result['absolute']['bank_floors_times_cap_power'][mode]) == scale*floor
    relative = result['relative']['result']
    rc = check_relative(relative, normalized, ctx)
    assert len(result['relative']['original_line_cover']) == len(relative['readout']['lines'])
    for old_line, new_line in zip(result['relative']['original_line_cover'], relative['readout']['lines']):
        check_original_line(old_line, new_line, basis, original)
    normalized_words = [v.matvec(inv, word) for word in reference_words]
    assert all(all(x.denominator == 1 for x in word) for word in normalized_words)
    assert all(v.energy(ctx['g'], word) <= original['cap'] for word in normalized_words)
    for item in absolute['vectors']:
        if any(item['passes'].values()):
            coeff = list(map(F, item['physical_coefficients']))
            assert all(v.evaluate_poly(coeff, ctx['monomials'], word) == 0 for word in normalized_words)
    for item in relative['vectors']:
        if item['passed']:
            coeff = list(map(cp, item['physical_coefficients']))
            for word in normalized_words:
                value = csum(cs(c, v.product_value(word, e)) for c,e in zip(coeff, rc['monomials']))
                assert value == Z, 'relative relation omits a physical candidate'
    absolute_checks = relative_checks = 0
    for selection in absolute['selectors']:
        if not selection.get('family_found'):
            continue
        for word in normalized_words:
            if any(word):
                assert not selection.get('nonzero_word_excluded')
                assert any(v.on_line(word, line, ctx['ci']) for line in selection.get('lines', []))
                absolute_checks += 1
    readout = relative['readout']
    if readout['readout_complete']:
        for word in normalized_words:
            if any(word):
                assert not readout['nonzero_word_excluded']
                assert any(v.on_line(word, line, ctx['ci']) for line in readout['lines'])
                relative_checks += 1
    return ctx, rc, dict(normalization_status=result['normalization']['status'],
                         absolute_relation_counts={name:r['relation_count'] for name,r in absolute['modes'].items()},
                         absolute_selectors=absolute_selections, relative_readout=rc['readout'],
                         relative_passing_rows=sum(r['passed'] for r in relative['vectors']),
                         full_bank_floors=dict(absolute=result['absolute']['bank_floors_times_cap_power'],
                                              relative=relative['bank_floor_times_cap_power']),
                         original_input_bits=u.written_bits(original), normalized_input_bits=u.written_bits(normalized),
                         result_max_rational_bits=u.written_bits(result),
                         complete_physical_ball_size=len(normalized_words),
                         absolute_physical_cover_checks=absolute_checks, relative_physical_cover_checks=relative_checks)


def check_checkpoints(wrapper, result=None):
    files = wrapper['checkpoints']
    for name, digest in files.items():
        assert Path(name).name == name
        assert hashlib.sha256((ROOT/'run'/name).read_bytes()).hexdigest() == digest
    if result is None:
        return
    record = wrapper['record']
    phases = record['phases']
    assert [p['phase'] for p in phases] == ['normalization', 'absolute', 'relative']
    expected = dict(normalization=dict(original_input=result['original_input'], normalized_input=result['normalized_input'],
                                      certificate=result['normalization']),
                    absolute=result['absolute'], relative=result['relative'])
    assert set(files) == {p['file'] for p in phases}
    for phase in phases:
        assert files[phase['file']] == phase['sha256']
        assert json.loads((ROOT/'run'/phase['file']).read_text()) == expected[phase['phase']]


def corruption_checks(saved):
    if not saved:
        return dict(status='not_run', reason='no complete result')
    original, result, ctx, rc = saved[0]
    corrupt = copy.deepcopy(result)
    action = corrupt['normalization']['action']
    action[0][0] = str(F(action[0][0])+1)
    bad_kernel = copy.deepcopy(result['relative']['result'])
    entry = bad_kernel['kernel'][0][0]
    entry[0] = str(F(entry[0])+1)
    bad_readout = copy.deepcopy(result['relative']['result']['readout'])
    bad_readout['gaussian_relation_rank'] += 1
    trials = [
        ('corrupted_normalization_action', lambda: check_normalization(original, corrupt)),
        ('corrupted_relative_kernel', lambda: check_relative(bad_kernel, result['normalized_input'], ctx)),
        ('corrupted_Gaussian_readout', lambda: check_readout(bad_readout, rc['relations'], rc['multipliers'], ctx))]
    outcomes = []
    for name, trial in trials:
        try:
            trial()
        except (AssertionError, ValueError, ZeroDivisionError):
            outcomes.append(dict(corruption=name, rejected=True))
        else:
            raise AssertionError('corruption accepted: '+name)
    return outcomes


def main():
    started = time.monotonic()
    freeze = json.loads((ROOT/'freeze.json').read_text())
    for name, digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest
    panel_raw = (ROOT/'panel.json').read_bytes()
    panel = json.loads(panel_raw)
    provenance = json.loads((ROOT/'provenance.json').read_text())
    records = json.loads((ROOT/'run/results.json').read_text())
    assert panel['format'] == 'normalized-norm-relation-acquisition-v1'
    assert records['panel_sha256'] == provenance['panel_sha256'] == hashlib.sha256(panel_raw).hexdigest()
    for key, path in [('source_panel_sha256', 'panel.json'), ('source_results_sha256', 'run/results.json'),
                      ('source_check_sha256', 'run/independent_results_v2.json')]:
        assert provenance[key] == hashlib.sha256((OLD/path).read_bytes()).hexdigest()
    old_records = json.loads((OLD/'run/results.json').read_text())
    comparison = [dict(id=c['id'], relation_counts={k:r['relation_count'] for k,r in c['record']['result']['modes'].items()})
                  for c in old_records['cases']]
    assert provenance['original_comparison'] == comparison
    words, inspected = physical_references(panel)
    assert len(records['cases']) == len(panel['cases']) == 4
    outcomes, saved, unavailable = [], [], []
    for index, (original, wrapper) in enumerate(zip(panel['cases'], records['cases'])):
        before = time.monotonic()
        assert wrapper['id'] == original['id'] and wrapper['index'] == index
        process, record = wrapper['process'], wrapper['record']
        assert process['cap_seconds'] == 30 and process['status'] in ('exited', 'timeout')
        if record['status'] != 'completed':
            check_checkpoints(wrapper)
            unavailable.append(original['id'])
            outcomes.append(dict(id=original['id'], verification='NOT_COMPLETED', record_status=record['status'], process=process))
            continue
        assert process['status'] == 'exited' and process['returncode'] == 0
        result = record['result']
        check_checkpoints(wrapper, result)
        ctx, rc, details = check_complete_case(original, result, words[original['id']])
        saved.append((original, result, ctx, rc))
        outcomes.append(dict(id=original['id'], verification='PASS', **details,
                             physical_integer_points_inspected=inspected[original['id']], seconds=time.monotonic()-before))
    output = dict(verification='PASS' if not unavailable else 'PARTIAL', unavailable_cases=unavailable,
                  cases=outcomes, corruption_checks=corruption_checks(saved),
                  producer_instrumentation=['LLL operation totals except GS count identity', 'maximum intermediate bit heights', 'phase times'],
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  result_sha256=hashlib.sha256((ROOT/'run/results.json').read_bytes()).hexdigest(),
                  seconds=time.monotonic()-started)
    with (ROOT/'run/independent_results.json').open('x') as stream:
        json.dump(output, stream, indent=2)
        stream.write('\n')
    print(json.dumps(dict(verification=output['verification'], completed=len(saved), seconds=output['seconds'])))
    return 0 if not unavailable else 1


if __name__ == '__main__':
    raise SystemExit(main())
