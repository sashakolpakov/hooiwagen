"""A finite primitive-coset proposal, with exact bounded support audits.

The proposal samples a binary-unit basis and fair nearest-plane tie bits.
It uses no Gaussian state, partition function, or shortest-vector input.
The audit supplies thresholds from separately verified examples. There is
no uniform lower bound on its short-vector success probability.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import subprocess

from binary_ramified import evaluate, unit_table
from dyadic_counterexample import make_gram
from exact_svp import energy, ldl
from scalar_schur import (
    add, congruence, identity, inverse, matmul, matrix_vector, power,
    scale, shift_matrix,
)
from sunit_probe import determinant


def lll_basis(g):
    """Request only LLL; independently check integrality and reduction."""
    n = len(g)
    literal = '['+';'.join(','.join(str(int(x)) for x in row) for row in g)+']'
    script = ('default(realprecision,100);\n'
              f'taskgram={literal};\n'
              'taskbasis=qflllgram(taskgram,1);\n'
              f'print(vector({n},i,vector({n},j,taskbasis[i,j])));\n')
    result = subprocess.run(['/opt/homebrew/bin/gp', '-fq'], input=script,
                            text=True, capture_output=True, timeout=30, check=True)
    basis = tuple(map(tuple, json.loads(result.stdout)))
    assert len(basis) == n and all(len(row) == n for row in basis)
    assert all(isinstance(z, int) for row in basis for z in row)
    assert abs(determinant(basis)) == 1
    lower, pivots = ldl(congruence(g, basis))
    assert all(abs(lower[i][j]) <= F(51, 100) for i in range(n) for j in range(i))
    assert all(pivots[i] >= (F(3, 4)-lower[i][i-1]**2)*pivots[i-1]
               for i in range(1, n))
    return basis


def prepare(g, kernel_basis, delta):
    lower, _ = ldl(congruence(g, kernel_basis))
    center = tuple(-x for x in matrix_vector(inverse(kernel_basis), delta))
    assert all((2*x).denominator == 1 for x in center)
    return lower, center


def choices(center):
    k = center.numerator//center.denominator
    residual = center-k
    return (k,) if residual < F(1, 2) else (k+1,) if residual > F(1, 2) else (k, k+1)


def sample(kernel_basis, delta, data, coins):
    """One deterministic map from exactly D fair bits to a coset point."""
    lower, center = data
    n = len(delta)
    assert len(coins) == n and all(b in (0, 1) for b in coins)
    z = [0]*n
    for i in reversed(range(n)):
        conditional = center[i]-sum(lower[j][i]*(z[j]-center[j]) for j in range(i+1, n))
        options = choices(conditional)
        z[i] = options[coins[i]] if len(options) == 2 else options[0]
    return tuple(a+b for a, b in zip(delta, matrix_vector(kernel_basis, z)))


def audit_support(g, kernel_basis, delta, bound, node_limit=8192):
    """Explore a bounded prefix; count only explicitly verified good mass."""
    data = prepare(g, kernel_basis, delta)
    lower, center = data
    n, z, coins = len(delta), [0]*len(delta), [0]*len(delta)
    nodes = leaves = 0
    good = visited = F(0)
    witness = None
    minimum_found = None
    stopped = False

    def visit(i, mass):
        nonlocal nodes, leaves, good, visited, witness, minimum_found, stopped
        if nodes == node_limit:
            stopped = True
            return
        nodes += 1
        if i < 0:
            leaves += 1
            v = tuple(a+b for a, b in zip(delta, matrix_vector(kernel_basis, z)))
            assert sample(kernel_basis, delta, data, coins) == v
            q = energy(g, v)
            assert q > 0
            minimum_found = q if minimum_found is None else min(minimum_found, q)
            visited += mass
            if q <= bound:
                good += mass
                witness = v
            return
        conditional = center[i]-sum(lower[j][i]*(z[j]-center[j]) for j in range(i+1, n))
        options = choices(conditional)
        for bit, value in enumerate(options):
            z[i], coins[i] = value, bit
            visit(i-1, mass/len(options))

    visit(n-1, F(1))
    assert 0 <= good <= visited <= 1
    assert stopped or visited == 1
    return {'verified_good_mass': good, 'visited_mass': visited,
            'tree_complete': not stopped, 'nodes': nodes, 'leaves': leaves,
            'minimum_found': minimum_found, 'witness': witness}


def audit(g, j, delta, n, bound, preprocess=True):
    d = len(g)
    assert d % n == 0 and congruence(g, j) == g
    base = lll_basis(g) if preprocess else identity(d)
    pi = add(identity(d), scale(-1, j))
    powers = [identity(d)]
    for _ in range(n-1):
        powers.append(matmul(powers[-1], j))
    family = [evaluate(u, powers) for _, u in unit_table(n)]
    family += [inverse(u) for u in family]
    records, total_good = [], F(0)
    for index, unit in enumerate(family):
        assert all(F(x).denominator == 1 for row in unit for x in row)
        unit = tuple(tuple(int(x) for x in row) for row in unit)
        assert abs(determinant(unit)) == 1
        kernel = matmul(pi, matmul(unit, base))
        record = audit_support(g, kernel, delta, bound)
        total_good += record['verified_good_mass']
        records.append({'basis_index': index, **record})
        # A support audit is a diagnostic, not part of proposal preparation.
        # One verified positive summand already lower-bounds the full mixture.
        if total_good:
            break
    lower = total_good/(2*n)
    return {'dimension': d, 'degree': n, 'ring_rank': d//n,
            'threshold_B': bound, 'LLL_preprocessing': preprocess,
            'full_mixture_bases': 2*n, 'audited_basis_prefix': len(records),
            'verified_mixture_success_lower_bound': lower, 'basis_audits': records,
            'uses_shortest_vector_or_Gaussian_oracle': False}


def fixtures():
    for n in (2, 4, 8, 16):
        yield f'standard_{n}', identity(n), shift_matrix(n), (1,)+(0,)*(n-1), n, 1
    yield 'norm_97', make_gram(), shift_matrix(16), (1,)+(0,)*15, 16, 10
    p = json.loads(Path(__file__).with_name('nonfree_class.json').read_text())
    g, j = tuple(map(tuple, p['gram'])), tuple(map(tuple, p['action']))
    delta = (1,)+(0,)*31
    yield 'nonfree_order_17', g, j, delta, 32, 3
    pi = add(identity(32), scale(-1, j))
    yield 'nonfree_deformation', add(scale(16, g), congruence(g, pi)), j, delta, 32, 54
    n, j4 = 4, shift_matrix(4)
    unit = add(identity(n), add(j4, scale(-1, power(j4, 3))))
    assert abs(determinant(unit)) == 1
    for exponent in (2, 8, 32):
        yield f'quartic_unit_power_{exponent}', congruence(identity(n), power(unit, exponent)), \
            j4, (1, 0, 0, 0), n, 1
    # Isometric distortion of the genuinely nonfree module, minimum unchanged.
    unit = evaluate((0,)+(1,)*31, [power(j, i) for i in range(32)])
    assert abs(determinant(unit)) == 1
    yield 'nonfree_unit_distortion', congruence(g, power(unit, 2)), j, delta, 32, 3


def main():
    records = []
    for name, g, j, delta, n, bound in fixtures():
        raw = audit_support(g, add(identity(len(g)), scale(-1, j)), delta, bound)
        record = {'input': name, 'raw_identity_basis': raw,
                  **audit(g, j, delta, n, bound)}
        if name.startswith('quartic_unit_power'):
            record['without_LLL'] = audit(g, j, delta, n, bound, preprocess=False)
        records.append(record)
        print(json.dumps({'input': name, 'raw_good_mass': str(raw['verified_good_mass']),
                          'verified_mixture_success_lower_bound':
                              str(record['verified_mixture_success_lower_bound']),
                          'audited_basis_prefix': record['audited_basis_prefix']}), flush=True)
    output = {'all_exact_checks_passed': True, 'records': records,
              'uniform_inverse_quasipolynomial_success_proved': False,
              'coherent_circuit_semantics_formalized': False,
              'quasipolynomial_exact_svp_proved': False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output, default=str, indent=2)+'\n')


if __name__ == '__main__':
    main()
