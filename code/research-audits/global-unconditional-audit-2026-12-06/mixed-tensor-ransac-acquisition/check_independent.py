"""Independent exact mixed-bank, integer-value, and zero-lock checks.

No new optimizer or producer is imported. Only pinned prior checker
utilities are reused; their guarded mains are never invoked.
"""
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
import copy
import hashlib
import importlib.util
import json
import random
import sys
import time
from flint import fmpz_mat
import sympy as sp

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parent
UTILITY = ROOT.parent/'normalized-norm-relation-acquisition'/'check_independent.py'
PIN = '9f60ee0851aafff4626f7b2cceadd88380f75a3dfce0ee2f7c48fe0a1c1b4fe6'
assert hashlib.sha256(UTILITY.read_bytes()).hexdigest() == PIN
spec = importlib.util.spec_from_file_location('pinned_normalized_checks', UTILITY)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
u, v = old.u, old.v
Z, ONE, I = old.Z, old.ONE, old.I
cp, ca, cm, cs, cc, cd, csum = old.cp, old.ca, old.cm, old.cs, old.cc, old.cd, old.csum
PAIRS = [(i,j) for i in range(3) for j in range(i,3)]


def addmat(a, b, scale=F(1)):
    return [[x+scale*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def cols(a, first, last=None):
    return [row[first:last] for row in a]


def append_column(a, x):
    return [row+[value] for row,value in zip(a,x)]


def integral(a):
    return all(x.denominator == 1 for row in a for x in row)


def dotmetric(a, g, b):
    return sum(x*y for x,y in zip(a,v.matvec(g,b)))


def conditional(s, m):
    if not m or not m[0]:
        return s
    sm = u.mm(s,m)
    middle = v.inverse(u.mm(u.transpose(m),sm))
    return addmat(s,u.mm(u.mm(sm,middle),u.transpose(sm)),F(-1))


def check_completion(record, m, s):
    b = u.matrix(record['basis_completion'])
    assert len(b) == len(b[0]) == 12 and integral(b)
    assert abs(u.determinant(b)) == 1
    rank = len(m[0])
    assert cols(b,0,rank) == m
    tail = cols(b,rank)
    q = u.mm(u.mm(u.transpose(tail),conditional(s,m)),tail)
    assert u.matrix(record['quotient_gram']) == q
    return b,q


def complex_mm(a,b):
    return [[csum(cm(x,y) for x,y in zip(row,column))
             for column in zip(*b)] for row in a]


def ambient_kernel(gram, monomials, columns):
    """Symmetric quartic contraction, independent of field-norm kernels."""
    inverse = v.inverse(gram)
    matrices = old.quadratic_matrices(columns,monomials)
    right = [[[csum(cs(a[i][k],inverse[k][j]) for k in range(8))
               for j in range(8)] for i in range(8)] for a in matrices]
    products = {}
    traces = {}
    for i in range(3):
        for k in range(3):
            products[i,k] = complex_mm(right[i],[[cc(z) for z in row] for row in right[k]])
            traces[i,k] = csum(products[i,k][j][j] for j in range(8))
    answer = []
    for i,j in PAIRS:
        row = []
        for k,l in PAIRS:
            trace4 = csum(cm(products[i,k][a][b],products[j,l][b][a])
                          for a in range(8) for b in range(8))
            bracket = csum((cm(traces[i,k],traces[j,l]),
                            cm(traces[i,l],traces[j,k]),cs(trace4,4)))
            # Canonical pairing is bracket/6. The degree-four holomorphic
            # product-reference factor is 3/128, hence bracket/256.
            row.append(cs(bracket,F(1,256)))
        answer.append(row)
    return answer


def check_bank(data, bank, gram, chart_inverse):
    monomials,raw,columns,scales = old.relative_columns(chart_inverse)
    assert data['monomials'] == list(map(list,monomials))
    assert old.crows(data['columns']) == columns
    assert list(map(F,data['multipliers'])) == scales
    assert bank['pairs'] == list(map(list,PAIRS))
    multipliers = [scales[i]*scales[j] for i,j in PAIRS]
    assert list(map(F,bank['multipliers'])) == multipliers
    kernel = ambient_kernel(gram,monomials,columns)
    assert old.crows(bank['kernel']) == kernel, 'mixed ambient kernel mismatch'
    assert all(kernel[i][j] == cc(kernel[j][i]) for i in range(6) for j in range(6))
    vand = [[F(1),F(a+b),F(a*a+b*b),F(a*b),F(a*b*(a+b)),F(a*a*b*b)] for a,b in PAIRS]
    assert u.matrix(bank['vandermonde_inverse']) == v.inverse(vand)
    evalkernel = [[csum(cs(kernel[i][j],vand[a][i]*vand[b][j]/(multipliers[i]*multipliers[j]))
                       for i in range(6) for j in range(6)) for b in range(6)] for a in range(6)]
    assert old.crows(bank['evaluation_kernel']) == evalkernel
    s = old.realify(kernel)
    assert u.matrix(bank['realified_gram']) == s
    v.independent_gs(s)
    points = [p for total in range(5) for p in u.compositions(total,8)]
    assert len(points) == 495 and bank['simplex_points'] == list(map(list,points))
    rows = []
    for point,saved in zip(points,bank['evaluations']):
        values = [csum(cs(c,v.product_value(point,e)) for c,e in zip(column,monomials)) for column in columns]
        products = [cm(values[i],values[j]) for i,j in PAIRS]
        assert list(map(cp,saved)) == products
        assert all(c.denominator == 1 for pair in products for c in pair)
        rows.extend(([z[0] for z in products]+[-z[1] for z in products],
                     [z[1] for z in products]+[z[0] for z in products]))
    assert len(bank['evaluations']) == 495
    h,p = u.matrix(bank['value_row_hnf']),u.matrix(bank['integer_value_basis'])
    assert len(h) == len(h[0]) == 12 and integral(h)
    assert u.mm(h,p) == u.identity(12)
    assert integral(u.mm(rows,p)), 'claimed value lattice omits a test value'
    # Independent Smith-index equality plus row inclusion proves the FULL
    # row lattice; no 990-by-990 HNF transform need be supplied.
    smith = fmpz_mat([[int(x) for x in row] for row in rows]).snf()
    index = 1
    for i in range(12):
        index *= abs(int(smith[i,i]))
    assert index > 0 and abs(u.determinant(h)) == index, 'wrong full value-lattice index'
    full = u.mm(u.mm(u.transpose(p),s),p)
    assert u.matrix(bank['full_gram']) == full
    v.independent_gs(full)
    action0 = [[F(0)]*12 for _ in range(12)]
    for i in range(6):
        action0[i][i+6] = -1
        action0[i+6][i] = 1
    action = u.mm(u.mm(h,action0),p)
    assert u.matrix(bank['i_action']) == action and integral(action)
    assert u.mm(u.mm(u.transpose(action),full),action) == full
    assert bank['counts'] == dict(simplex_points=495,quadratic_evaluations=1485,
        product_evaluations=2970,local_permanents=36,relative_field_norms=36,hnf_rows=990,hnf_columns=12)
    return dict(monomials=monomials,columns=columns,kernel=kernel,gram=full,
                basis=p,action=action,index=index,multipliers=multipliers)


def check_closure(bank, record, cap, case_index):
    s,p,action = bank['gram'],bank['basis'],bank['action']
    threshold = F(1,cap**4)
    m = [[] for _ in range(12)]
    steps = record['steps']
    position = 0

    def accept(expected,reason):
        nonlocal m,position
        # A supplied integer vector already in the known-zero span needs
        # no new record. Use exact rank, never floating-point tolerance.
        if u.rank(append_column(m,expected)) == len(m[0]):
            return None
        step = steps[position]
        position += 1
        j = len(m[0])
        assert step['rank_before'] == j and step['reason'] == reason
        assert u.matrix(step['input_vector']) == [[x] for x in expected]
        b,q = check_completion(step,m,s)
        coords = v.matvec(v.inverse(b),expected)
        assert all(x.denominator == 1 for x in coords)
        divisor = gcd(*(int(x) for x in coords[j:]))
        assert divisor > 0 and step['quotient_divisor'] == divisor
        primitive = [x/divisor for x in coords[j:]]
        assert u.matrix(step['primitive_tail']) == [[x] for x in primitive]
        raw = v.matvec(cols(b,j),primitive)
        assert u.matrix(step['unreduced_lift']) == [[x] for x in raw]
        lift = [row[0] for row in u.matrix(step['lift'])]
        assert all(x.denominator == 1 for x in lift)
        difference = v.matvec(v.inverse(b),[x-y for x,y in zip(lift,raw)])
        assert all(x.denominator == 1 for x in difference[:j]) and not any(difference[j:])
        norm = dotmetric(lift,conditional(s,m),lift)
        assert F(step['conditional_norm']) == norm and 0 < norm < threshold
        original = dotmetric(lift,s,lift)
        assert F(step['original_norm']) == original
        if j:
            mu,pivots = v.independent_gs(u.mm(u.mm(u.transpose(m),s),m))
            stars = []
            for i in range(j):
                star = [row[i] for row in m]
                for k in range(i):
                    star = [a-mu[i][k]*b0 for a,b0 in zip(star,stars[k])]
                stars.append(star)
            assert all(abs(dotmetric(star,s,lift)/pivot) <= F(1,2)
                       for star,pivot in zip(stars,pivots))
        assert original < (1+F(j,4))*threshold, 'original-coordinate height refresh failed'
        m = append_column(m,lift)
        return lift

    def pair(vector,reason):
        first = accept(vector,reason)
        if first is not None:
            accept(v.matvec(action,first),reason+'_i_partner')
        assert u.rank([a+b for a,b in zip(m,u.mm(action,m))]) == len(m[0]), 'known zeros not i-stable'

    rng = random.Random(2026120607+case_index)
    factors = [[1,a,a*a] for a in range(3)]+[[0,0,1]]
    assert len(record['sparse_attempts']) == 8
    passed_count = 0
    for trial,attempt in enumerate(record['sparse_attempts']):
        a,b = rng.sample(range(4),2)
        assert attempt['trial'] == trial and attempt['factor_indices'] == [a,b]
        raw = [F(factors[a][i]*factors[b][j]+(factors[a][j]*factors[b][i] if i!=j else 0))/bank['multipliers'][k]
               for k,(i,j) in enumerate(PAIRS)]
        denominator = lcm(*(x.denominator for x in raw))
        coefficients = [denominator*x for x in raw]+[F(0)]*6
        vector = v.matvec(v.inverse(p),coefficients)
        assert all(x.denominator == 1 for x in vector)
        assert attempt['clearing_denominator'] == denominator
        assert u.matrix(attempt['physical_bank_coefficients']) == [[x] for x in coefficients]
        assert u.matrix(attempt['integer_value_coordinates']) == [[x] for x in vector]
        norm = dotmetric(vector,s,vector)
        passed = norm < threshold
        assert F(attempt['norm']) == norm and attempt['passed'] == passed
        passed_count += passed
        if passed and len(m[0]) < 12:
            pair(vector,'sparse_'+str(trial))
    reductions = record['reductions']
    for number,reduction in enumerate(reductions):
        assert reduction['rank_before'] == len(m[0]) < 12
        b,q = check_completion(reduction,m,s)
        transform,reduced,pivots = old.check_lll(reduction['lll'],q)
        passing = [i for i,row in enumerate(reduced) if row[i] < threshold]
        assert reduction['passing_rows'] == passing
        assert F(reduction['minimum_gs_times_cap_power']) == min(pivots)*cap**4
        if not passing:
            assert number == len(reductions)-1 and 'selected_row' not in reduction
            break
        selected = passing[0]
        assert reduction['selected_row'] == selected
        vector = v.matvec(cols(b,len(m[0])),transform[selected])
        pair(vector,'quotient_lll_'+str(number))
    assert position == len(steps) and len(steps) == len(m[0]) <= 12
    assert u.matrix(record['known_zero_basis']) == m and record['rank'] == len(m[0])
    if len(m[0]) < 12:
        assert reductions and not reductions[-1]['passing_rows'], 'unfinished closure marked complete'
    coefficients = u.mm(p,m)
    relations = [[(coefficients[i][j],coefficients[i+6][j]) for i in range(6)] for j in range(len(m[0]))]
    assert old.crows(record['gaussian_relations']) == relations
    assert record['counts'] == dict(sparse_attempts=8,accepted_sparse_attempts=passed_count,
        lll_calls=len(reductions),rank_increases=len(steps))
    return dict(relations=relations,basis=m,rank=len(m[0]),steps=len(steps),lll_calls=len(reductions))


def polynomial(record, variables):
    result = sp.Integer(0)
    seen = set()
    for term in record:
        exponent = tuple(term['exponents'])
        assert len(exponent) == len(variables) and all(isinstance(x,int) and x >= 0 for x in exponent)
        assert exponent not in seen
        seen.add(exponent)
        a,b = cp(term['coefficient'])
        assert a or b
        coefficient = sp.Rational(a)+sp.I*sp.Rational(b)
        result += coefficient*sp.prod(z**e for z,e in zip(variables,exponent))
    return sp.Poly(result,*variables,extension=sp.I).as_expr()


def check_groebner(generators, recorded, variables):
    # This exact library replay is separate from producer imports and is
    # used only for tiny declared systems. Its native work is timed, not
    # advertised as the general one-block-QE complexity theorem.
    expected = sp.groebner(generators,*variables,extension=sp.I)
    saved = [polynomial(row,variables) for row in recorded]
    assert saved == [p.as_expr() for p in expected.polys], 'false Groebner/consensus artifact'
    return expected


def field_rep(coefficients,z):
    return sum(sp.Rational(F(a))*z**(len(coefficients)-1-i) for i,a in enumerate(coefficients))


def check_field(record, equations, selected):
    z,t,x,y = sp.symbols('primitive slope e1 e2')
    f = sp.Poly(field_rep(record['minimal_polynomial'],z),z,domain=sp.QQ)
    assert f.degree() >= 2 and f.LC() == 1 and f.is_irreducible
    reps = record['representations']
    assert set(reps) == {'i','e1','e2'}
    ii,aa,bb = (field_rep(reps[name],z) for name in ('i','e1','e2'))
    assert all(sp.Poly(w,z).degree() < f.degree() for w in (ii,aa,bb))
    assert sp.rem(ii**2+1,f.as_expr(),z) == 0
    if selected == 'infinity_mixed':
        assert sp.rem(bb,f.as_expr(),z) == 0
    for equation in equations:
        substituted = sp.expand(equation.subs({x:aa,y:bb,sp.I:ii},simultaneous=True))
        assert sp.rem(substituted,f.as_expr(),z) == 0, 'joint field point misses an original equation'
    resultant = sp.Poly(sp.resultant(f.as_expr(),t*t-aa*t+bb,z),t,domain=sp.QQ).monic()
    assert list(map(F,record['resultant'])) == list(map(F,resultant.all_coeffs()))
    zeta = sp.sqrt(2)*(1+sp.I)/2
    field = sp.QQ.algebraic_field(zeta)
    unit,factors = sp.factor_list(resultant.as_expr(),t,extension=zeta)
    assert unit == 1
    assert list(map(F,record['factorization_unit'])) == [F(1),F(0),F(0),F(0)]
    roots = set()
    product = sp.Poly(1,t,extension=zeta)
    assert len(record['factorization']) == len(factors)
    for (factor,multiplicity),saved in zip(factors,record['factorization']):
        fp = sp.Poly(factor,t,extension=zeta)
        assert saved['multiplicity'] == multiplicity and multiplicity >= 1
        product *= fp**multiplicity
        coefficients = [tuple(map(F,row)) for row in saved['coefficients']]
        assert all(len(row) == 4 for row in coefficients)
        rebuilt = sum(sum(sp.Rational(c)*zeta**j for j,c in enumerate(row))*t**(len(coefficients)-1-i)
                      for i,row in enumerate(coefficients))
        assert sp.Poly(rebuilt,t,extension=zeta) == fp
        if fp.degree() != 1:
            continue
        root = field.from_sympy(-fp.nth(0)/fp.nth(1))
        coeff = list(map(F,root.to_list()))
        vector = tuple(reversed([F(0)]*(4-len(coeff))+coeff))
        value = v.E0
        for rational in resultant.all_coeffs():
            value = v.ea(v.em(value,vector),(F(rational),F(0),F(0),F(0)))
        assert value == v.E0
        roots.add(vector)
    assert product == sp.Poly(resultant.as_expr(),t,extension=zeta)
    claimed = [tuple(map(F,row)) for row in record['roots_in_field']]
    assert len(set(claimed)) == len(claimed) and set(claimed) == roots
    return roots


def check_fitter(data, bank, closure, record, case_index, ctx):
    relations = closure['relations']
    rank = old.crank(relations)
    ann = old.crows(record['annihilator'])
    assert len(ann) == old.crank(ann) == 6-rank
    assert all(csum(cm(a,b) for a,b in zip(row,column)) == Z for row in relations for column in ann)
    x,y,z = sp.symbols('e1 e2 auxiliary')
    patterns = [1,x,x*x-2*y,y,x*y,y*y]
    scales = bank['multipliers']
    equations = [sp.expand(sum((sp.Rational(row[j][0])+sp.I*sp.Rational(row[j][1]))*patterns[j]/sp.Rational(scales[j])
                              for j in range(6))) for row in ann]
    assert [polynomial(row,[x,y]) for row in record['equations']] == equations
    counts = record['counts']
    if not ann:
        assert record['status'] == 'complete_nonzero_exclusion'
        assert record['readout_complete'] and record['nonzero_word_excluded']
        assert not record['lines'] and not record['trials'] and all(value == 0 for value in counts.values())
        return dict(status=record['status'],complete=True,lines=0,relation_rank=rank)
    rng = random.Random(2026120707+case_index)
    consensus_calls = 0
    zero_solves = slices = 0
    assert len(record['trials']) <= 8
    for number,trial in enumerate(record['trials']):
        assert trial['trial'] == number
        weights = [[rng.randrange(64) for _ in equations] for _ in range(3)]
        assert trial['weights'] == weights
        compressed = [sp.expand(sum(a*f for a,f in zip(row,equations))) for row in weights]
        assert [polynomial(row,[x,y]) for row in trial['compressed']] == compressed
        gb = check_groebner(compressed,trial['groebner'],[x,y])
        consensus = True
        records = trial['consensus']
        for j,item in enumerate(records):
            assert item['equation_index'] == j and j < len(equations)
            proof = check_groebner(compressed+[z*equations[j]-1],item['groebner'],[z,x,y])
            passed = len(proof.polys) == 1 and proof.polys[0].as_expr() == 1
            assert item['passed'] == passed
            consensus_calls += 1
            if not passed:
                assert j == len(records)-1
                consensus = False
                break
        if consensus:
            assert len(records) == len(equations)
        assert trial['full_consensus'] == consensus
        if not consensus:
            assert 'sampling' not in trial
            continue
        assert number == len(record['trials'])-1
        sample = trial['sampling']
        kind = sample['kind']
        polys = [p.as_expr() for p in gb.polys]
        if kind == 'empty':
            assert polys == [1] and record.get('finite_family_empty')
        elif kind == 'all_parameters':
            assert not polys
        elif kind in ('zero_dimensional','unsupported_no_exact_sample'):
            assert gb.is_zero_dimensional and polys != [1]
            zero_solves += 1
        else:
            assert kind in ('positive_dimensional_slice','unsupported_no_slice_sample')
            assert not gb.is_zero_dimensional and polys
            order = [(x,y,a) for a in range(3)]+[(y,x,a) for a in range(3)]
            assert len(sample['attempts']) <= 6
            for attempt,(fixed,free,value) in zip(sample['attempts'],order):
                assert attempt['fixed'] == str(fixed) and attempt['value'] == value
                common = sp.Poly(0,free,extension=sp.I)
                for f in polys:
                    common = sp.gcd(common,sp.Poly(f.subs(fixed,value),free,extension=sp.I))
                assert polynomial(attempt['gcd'],[free]) == common.as_expr()
                expected_roots = 1 if common.is_zero else (common.sqf_part().degree() if common.degree()>0 else 0)
                assert attempt['root_count'] == expected_roots
                slices += 1
    assert counts['random_trials'] == counts['compression_groebner_calls'] == len(record['trials'])
    assert counts['consensus_groebner_calls'] == consensus_calls
    assert counts['zero_dimensional_solves'] == zero_solves and counts['slices'] == slices
    inf2 = all(row[5] == Z for row in ann)
    assert record['infinity_squared_accepted'] == inf2
    infinity_eq = [sp.expand((sp.Rational(row[2][0])+sp.I*sp.Rational(row[2][1]))/sp.Rational(scales[2])
                    +(sp.Rational(row[4][0])+sp.I*sp.Rational(row[4][1]))*x/sp.Rational(scales[4])
                    +(sp.Rational(row[5][0])+sp.I*sp.Rational(row[5][1]))*x*x/sp.Rational(scales[5])) for row in ann]
    assert [polynomial(row,[x]) for row in record['infinity_mixed_equations']] == infinity_eq
    if 'infinity_gcd' in record:
        common = sp.Poly(0,x,extension=sp.I)
        for f in infinity_eq:
            common = sp.gcd(common,sp.Poly(f,x,extension=sp.I))
        assert polynomial(record['infinity_gcd'],[x]) == common.as_expr()
        assert counts['infinity_gcd_calls'] == len(infinity_eq)
    else:
        assert counts['infinity_gcd_calls'] == 0
    if not record['readout_complete']:
        assert record['status'] == 'declined_no_accepted_family'
        assert not record['nonzero_word_excluded'] and not record['lines']
        assert counts['joint_field_calls'] == counts['resultants'] == counts['field_factorizations'] == counts['line_intersections'] == 0
        return dict(status=record['status'],complete=False,lines=0,relation_rank=rank)
    selected = record['selected_chart']
    if selected == 'infinity_squared':
        assert inf2 and 'field_readout' not in record
        expected = {('infinity',)}
        assert counts['joint_field_calls'] == counts['resultants'] == counts['field_factorizations'] == 0
    else:
        assert not inf2 and selected in ('finite','infinity_mixed')
        original_equations = equations if selected == 'finite' else infinity_eq
        expected = check_field(record['field_readout'],original_equations,selected)
        if selected == 'infinity_mixed':
            expected.add(('infinity',))
        assert counts['joint_field_calls'] == counts['resultants'] == counts['field_factorizations'] == 1
    normalized = record['normalized_lines']
    actual = [v.check_line(line,ctx) for line in normalized]
    assert len(actual) == len(set(actual)) and set(actual) == expected
    assert len(record['lines']) == len(normalized) == counts['line_intersections']
    for original_line,normalized_line in zip(record['lines'],normalized):
        old.check_original_line(original_line,normalized_line,u.matrix(data['transport']),data['original_input'])
    assert record['nonzero_word_excluded'] == (not actual)
    assert record['status'] == ('complete_line_cover' if actual else 'complete_nonzero_exclusion')
    return dict(status=record['status'],complete=True,lines=len(actual),relation_rank=rank,selected_chart=selected)


def expected_input(item):
    result = item['record']['result']
    absolute,relative = result['absolute']['result'],result['relative']['result']
    return dict(id=item['id'],original_input=result['original_input'],normalized_input=result['normalized_input'],
        transport=result['normalization']['column_basis'],inverse_transport=result['normalization']['inverse_basis'],
        chart=absolute['chart'],chart_inverse=absolute['chart_inverse'],inverse_hermitian=absolute['inverse_hermitian'],
        columns=relative['columns'],monomials=relative['monomials'],multipliers=relative['multipliers'])


def context(data,source):
    result = source['record']['result']
    old.check_normalization(data['original_input'],result)
    g,j,c,ci,_ = v.check_chart(data['normalized_input'],result['absolute']['result'])
    assert u.matrix(data['chart']) == c and u.matrix(data['chart_inverse']) == ci
    assert u.matrix(data['transport']) == u.matrix(result['normalization']['column_basis'])
    return dict(g=g,j=j,chart=c,ci=ci)


def check_checkpoints(wrapper, result=None):
    files = wrapper['checkpoints']
    for name,digest in files.items():
        assert Path(name).name == name
        assert hashlib.sha256((ROOT/'run'/name).read_bytes()).hexdigest() == digest
    if result is None:
        return
    phases = wrapper['record']['phases']
    assert set(files) == {p['file'] for p in phases}
    completed = {}
    previous = -1
    for phase in phases:
        assert files[phase['file']] == phase['sha256']
        assert phase['worker_seconds'] >= previous
        previous = phase['worker_seconds']
        if phase['phase'] in ('bank','closure','readout'):
            assert phase['phase'] not in completed
            value = json.loads((ROOT/'run'/phase['file']).read_text())
            assert value == result[phase['phase']]
            completed[phase['phase']] = value
        else:
            assert phase['phase'] in ('closure_progress','ransac_trial','ransac_sample')
    assert set(completed) == {'bank','closure','readout'}


def physical_checks(data, bank, locked, readout, words, ctx):
    normalized = [v.matvec(u.matrix(data['inverse_transport']),word) for word in words]
    assert all(all(x.denominator == 1 for x in word) for word in normalized)
    assert all(v.energy(ctx['g'],word) <= data['original_input']['cap'] for word in normalized)
    checks = 0
    for word in normalized:
        values = [csum(cs(c,v.product_value(word,e)) for c,e in zip(column,bank['monomials']))
                  for column in bank['columns']]
        products = [cm(values[i],values[j]) for i,j in PAIRS]
        assert all(csum(cm(a,b) for a,b in zip(row,products)) == Z for row in locked['relations'])
        if any(word) and readout['readout_complete']:
            assert not readout['nonzero_word_excluded']
            assert any(v.on_line(word,line,ctx['ci']) for line in readout.get('normalized_lines',[]))
            checks += 1
    return dict(complete_ball_size=len(normalized),nonzero_cover_checks=checks)


def corruptions(saved):
    if not saved:
        return dict(status='not_run',reason='no completed case')
    data,result,ctx,bank,locked = saved[0]
    wrong_kernel = copy.deepcopy(result['bank'])
    wrong_kernel['kernel'][0][0][0] = str(F(wrong_kernel['kernel'][0][0][0])+1)
    wrong_basis = copy.deepcopy(result['bank'])
    wrong_basis['integer_value_basis'][0][0] = str(F(wrong_basis['integer_value_basis'][0][0])+1)
    trials = [('mixed_kernel',lambda:check_bank(data,wrong_kernel,ctx['g'],ctx['ci'])),
              ('full_integer_value_lattice',lambda:check_bank(data,wrong_basis,ctx['g'],ctx['ci']))]
    if result['closure']['steps']:
        wrong_step = copy.deepcopy(result['closure'])
        wrong_step['steps'][0]['conditional_norm'] = str(F(wrong_step['steps'][0]['conditional_norm'])+1)
        trials.append(('zero_lock_strict_bound',lambda:check_closure(bank,wrong_step,data['original_input']['cap'],ctx['case_index'])))
    else:
        wrong = copy.deepcopy(result['readout'])
        wrong['annihilator'].append([['0','0']]*6)
        trials.append(('relation_family_rank',lambda:check_fitter(data,bank,locked,wrong,ctx['case_index'],ctx)))
    out = []
    for name,trial in trials:
        try:
            trial()
        except (AssertionError,ValueError,ZeroDivisionError):
            out.append(dict(corruption=name,rejected=True))
        else:
            raise AssertionError('corruption accepted: '+name)
    return out


def main():
    started = time.monotonic()
    freeze = json.loads((ROOT/'freeze.json').read_text())
    for name,digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest
    panel_raw = (ROOT/'panel.json').read_bytes()
    panel = json.loads(panel_raw)
    provenance = json.loads((ROOT/'provenance.json').read_text())
    previous = ROOT.parent/'normalized-norm-relation-acquisition'
    for key,path in [('source_results_sha256','run/results.json'),('source_checker_sha256','run/independent_results.json'),
                     ('source_freeze_sha256','freeze.json')]:
        assert provenance[key] == hashlib.sha256((previous/path).read_bytes()).hexdigest()
    inherited_freeze = json.loads((previous/'freeze.json').read_text())
    for name,digest in inherited_freeze['sha256'].items():
        assert hashlib.sha256((previous/name).read_bytes()).hexdigest() == digest
    inherited = json.loads((previous/'run/results.json').read_text())
    inherited_check = json.loads((previous/'run/independent_results.json').read_text())
    assert inherited_check['verification'] == 'PASS'
    assert inherited_check['result_sha256'] == provenance['source_results_sha256']
    assert panel['format'] == 'mixed-tensor-ransac-acquisition-v1'
    assert panel['cases'] == [expected_input(item) for item in inherited['cases']]
    costs = [dict(id=item['id'],inherited_case_process_seconds=item['process']['seconds']) for item in inherited['cases']]
    assert provenance['inherited_preprocessing'] == costs
    records = json.loads((ROOT/'run/results.json').read_text())
    assert records['panel_sha256'] == hashlib.sha256(panel_raw).hexdigest()
    assert len(records['cases']) == len(panel['cases']) == 4
    words,inspected = old.physical_references(dict(cases=[data['original_input'] for data in panel['cases']]))
    outcomes,saved,unavailable = [],[],[]
    for index,(data,wrapper,source) in enumerate(zip(panel['cases'],records['cases'],inherited['cases'])):
        before = time.monotonic()
        assert wrapper['id'] == data['id'] and wrapper['index'] == index
        process,record = wrapper['process'],wrapper['record']
        assert process['cap_seconds'] == 45 and process['status'] in ('exited','timeout')
        if record['status'] != 'completed':
            assert record['status'] in ('failed','malformed_record','no_completed_record')
            check_checkpoints(wrapper)
            unavailable.append(data['id'])
            outcomes.append(dict(id=data['id'],verification='NOT_COMPLETED',record_status=record['status'],process=process))
            continue
        assert process['status'] == 'exited' and process['returncode'] == 0
        assert record['input_sha256'] == hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()
        result = record['result']
        assert result['id'] == data['id']
        check_checkpoints(wrapper,result)
        ctx = context(data,source)
        ctx['case_index'] = index
        bank = check_bank(data,result['bank'],ctx['g'],ctx['ci'])
        locked = check_closure(bank,result['closure'],data['original_input']['cap'],index)
        fitter = check_fitter(data,bank,locked,result['readout'],index,ctx)
        physical = physical_checks(data,bank,locked,result['readout'],words[data['id']],ctx)
        saved.append((data,result,ctx,bank,locked))
        outcomes.append(dict(id=data['id'],verification='PASS',value_lattice_index=bank['index'],
            known_zero_real_rank=locked['rank'],closure_lll_calls=locked['lll_calls'],fitter=fitter,
            physical=physical,physical_points_inspected=inspected[data['id']],
            maximum_rational_bits=u.written_bits(result),seconds=time.monotonic()-before))
    output = dict(verification='PASS' if not unavailable else 'PARTIAL',unavailable_cases=unavailable,
        cases=outcomes,corruption_checks=corruptions(saved),
        producer_instrumentation=['native Groebner/factorization internal operations',
                                 'LLL operation totals except recorded algebraic identities',
                                 'phase wall times','display-only algebraic sample strings'],
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        result_sha256=hashlib.sha256((ROOT/'run/results.json').read_bytes()).hexdigest(),
        inherited_preprocessing_seconds=sum(x['inherited_case_process_seconds'] for x in costs),
        seconds=time.monotonic()-started)
    with (ROOT/'run/independent_results.json').open('x') as stream:
        json.dump(output,stream,indent=2)
        stream.write('\n')
    print(json.dumps(dict(verification=output['verification'],completed=len(saved),seconds=output['seconds'])))
    return 0 if not unavailable else 1


if __name__ == '__main__':
    raise SystemExit(main())

