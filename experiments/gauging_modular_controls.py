"""Check short powers at an unknown order and a native two-catalog join.

Run with python3 experiments/gauging_modular_controls.py. Standard library only.
The native chart is constructed to test pricing at an unknown subgroup. The
underlying two signed-digit catalogs are small enough to join directly.
"""

from itertools import combinations, product
from math import gcd, prod
from random import Random


def centered(a, modulus):
    a %= modulus
    return a if 2 * a <= modulus else a - modulus


def divisors(factors):
    return [prod(parts) for parts in product(*[
        [q ** e for e in range(a + 1)] for q, a in factors.items()
    ])]


def unit_rectifications(labels, modulus, width):
    """Find every unit multiplier making the full set short modulo modulus."""
    pivot = next(a for a in labels if a % modulus)
    common = gcd(pivot, modulus)
    if common > width:
        return set()
    reduced = modulus // common
    inverse = pow(pivot // common, -1, reduced)
    answers = set()
    for i in range(-(width // common), width // common + 1):
        if not i:
            continue
        first = inverse * i % reduced
        for j in range(common):
            multiplier = first + j * reduced
            if gcd(multiplier, modulus) != 1:
                continue
            digits = tuple(centered(multiplier * a, modulus) for a in labels)
            if max(map(abs, digits)) <= width:
                answers.add(digits)
    return answers


def remove_common_support(value, divisor):
    """Remove all prime factors shared with divisor, without factoring value."""
    while True:
        shared = gcd(value, divisor)
        if shared == 1:
            return value
        value //= shared


def rough_digits(numerators, denominator, rough, width):
    coprime = remove_common_support(rough, denominator)
    live = [(coprime, ())] if coprime > 1 else []
    gcd_tests = 0
    for numerator in numerators:
        children = []
        for cofactor, prefix in live:
            for digit in range(-width, width + 1):
                child = gcd(cofactor, numerator - digit * denominator)
                gcd_tests += 1
                if child > 1:
                    children.append((child, prefix + (digit,)))
        assert prod(k for k, _ in children) <= coprime
        live = children
    return {digits for _, digits in live}, gcd_tests


def subgroup_candidates(labels, modulus, width):
    """Bound all rectified laws on unknown subgroups without factoring modulus."""
    assert gcd(modulus, *labels) == 1 and width >= 1
    candidates = set()
    radius = 2 * width
    small_probes = 0
    for trial in range(1, min(modulus, radius ** 2) + 1):
        if modulus % trial:
            continue
        small_probes += 1
        for multiplier in range(trial):
            if gcd(multiplier, trial) != 1:
                continue
            digits = tuple(centered(multiplier * h, trial) for h in labels)
            if max(map(abs, digits)) <= width:
                candidates.add(digits)

    rough = modulus
    for j in range(2, radius + 1):
        rough = remove_common_support(rough, j)
    rough_gcds = 0
    for pivot in labels:
        for pivot_digit in range(-width, width + 1):
            if not pivot_digit:
                continue
            laws, work = rough_digits([pivot_digit * h for h in labels],
                                      pivot, rough, width)
            candidates.update(laws)
            rough_gcds += work
    return candidates, small_probes, rough_gcds


def forest_exponents(edges, modulus):
    """Each edge is (row,column,exponent). Return all gauged exponents."""
    adjacency = {}
    for row, column, exponent in edges:
        a, b = ('row', row), ('col', column)
        adjacency.setdefault(a, []).append((b, exponent))
        adjacency.setdefault(b, []).append((a, -exponent))
    potentials = {}
    for vertex in adjacency:
        if vertex in potentials:
            continue
        potentials[vertex] = 0
        stack = [vertex]
        while stack:
            a = stack.pop()
            for b, exponent in adjacency[a]:
                if b not in potentials:
                    potentials[b] = (potentials[a] + exponent) % modulus
                    stack.append(b)
    return tuple((exp + potentials['row', row] - potentials['col', col]) % modulus
                 for row, col, exp in edges)


def small_checks():
    rng = Random(1901)
    cases = 0
    for factors in ({2: 2, 3: 1, 5: 1}, {3: 2, 5: 1, 7: 1}, {2: 4, 3: 1, 7: 1}):
        n = prod(q ** j for q, j in factors.items())
        for width in (1, 2, 5, 9):
            for _ in range(15):
                labels = [rng.randrange(n) for _ in range(4)]
                if gcd(n, *labels) != 1:
                    continue
                actual, _, _ = subgroup_candidates(labels, n, width)
                for m in divisors(factors):
                    if m <= 2 * width:
                        continue
                    brute = {tuple(centered(s * a, m) for a in labels)
                             for s in range(m) if gcd(s, m) == 1}
                    short = {x for x in brute if max(map(abs, x)) <= width}
                    assert short <= actual
                    assert unit_rectifications(labels, m, width) == short
                    cases += 1
    return cases


def two_control_checks():
    """Compare the Cramer branch against all controls at each divisor."""
    modulus = 2 * 3 * 17
    factors = {2: 1, 3: 1, 17: 1}
    rng = Random(13)
    cases = 0
    # The first matrix has rank one at 17 and rank two at 2 and 3.
    matrices = [[(1, 2), (2, 21), (3, 6)]]
    matrices.extend([[(rng.randrange(modulus), rng.randrange(modulus))
                      for _ in range(4)] for _ in range(5)])
    for matrix in matrices:
        for width in (1, 2):
            rough = modulus
            for j in range(2, 2 * width + 1):
                rough = remove_common_support(rough, j)
            proposals = {(0,) * len(matrix)}
            for trial in range(1, (2 * width) ** 2 + 1):
                if modulus % trial:
                    continue
                for a, b in product(range(trial), repeat=2):
                    vector = tuple(centered(a * u + b * v, trial) for u, v in matrix)
                    if max(map(abs, vector)) <= width:
                        proposals.add(vector)
            for j in range(2):
                column = [row[j] for row in matrix]
                for pivot in column:
                    for v in range(-width, width + 1):
                        laws, _ = rough_digits([v * h for h in column], pivot,
                                              rough, width)
                        proposals.update(laws)
            for i, j in combinations(range(len(matrix)), 2):
                a, b = matrix[i]
                c, d = matrix[j]
                det = a * d - b * c
                if not det:
                    continue
                for x, y in product(range(-width, width + 1), repeat=2):
                    numerators = [(d*x - b*y)*u + (a*y - c*x)*v for u, v in matrix]
                    laws, _ = rough_digits(numerators, det, rough, width)
                    proposals.update(laws)
            for trial in divisors(factors):
                for a, b in product(range(trial), repeat=2):
                    values = tuple(centered(a * u + b * v, trial) for u, v in matrix)
                    if max(map(abs, values)) <= width:
                        assert values in proposals
                cases += 1
    return cases


def crosscheck_below_five(n, p, omega):
    """All short words are a single double or the sum of 0..2 + 0..2 units."""
    from collections import defaultdict
    groups = defaultdict(list)
    groups[0].append(())
    powers = [pow(omega, j, p) for j in range(n)]
    assert all(2 * a % p for a in powers)
    for size in (1, 2):
        for sites in combinations(range(n), size):
            for signs in product((-1, 1), repeat=size):
                word = tuple(zip(sites, signs))
                key = sum(s * powers[j] for j, s in word) % p
                groups[key].append(word)
    for residue, left in groups.items():
        for a in left:
            support = {j for j, _ in a}
            for b in groups.get(-residue % p, ()):
                assert not (a or b) or any(j in support for j, _ in b), (a, b)


def check_prime_factors(factors):
    for q in factors:
        assert q >= 2
        assert all(q % t for t in range(2, int(q ** 0.5) + 1))


def native():
    n, p, omega = 64, 67280421310721, 2
    order = p - 1
    factors = {2: 8, 5: 1, 47: 1, 373: 1, 2998279: 1}
    check_prime_factors(factors)
    assert order == prod(q ** j for q, j in factors.items())
    # Lucas certificate from the known factorization also verifies primality.
    generator = next(g for g in range(2, 1000) if pow(g, order, p) == 1 and
                     all(gcd(pow(g, order // q, p) - 1, p) == 1 for q in factors))
    assert pow(omega, n, p) == p - 1
    subgroup = order // 5
    offset = pow(generator, 5, p)
    scramble = 2147483659
    assert gcd(scramble, order) == 1
    # The same two-row, one-column matrix is used for every pair. Its rows
    # express E^a=s_L, E^b=s_R. Each row has an extraneous monomial factor.
    a, b = scramble, scramble * (subgroup + 1) % order
    shift_a, shift_b = order // 3, order // 7
    edges = [(0, 0, shift_a), (0, 0, (shift_a + a) % order),
             (1, 0, shift_b), (1, 0, (shift_b + b) % order)]
    zeros_and_cycles = forest_exponents(edges, order)
    assert zeros_and_cycles == (0, a, 0, b)
    labels = (zeros_and_cycles[1], zeros_and_cycles[3])
    width = 1
    assert not unit_rectifications(labels, order, width)
    laws, probes, rough_gcds = subgroup_candidates(labels, order, width)
    assert (1, 1) in laws
    outputs = set()
    trials = 0
    lower_order_factor = 2998279
    for parity in (0, 1):
        left = {(-s * 2 * pow(omega, j, p)) % p: (j, 2 * s)
                for j in range(parity, n, 2) for s in (-1, 1)}
        right = {(s * pow(omega, j, p)) % p: (j, s)
                 for j in range(1 - parity, n, 2) for s in (-1, 1)}
        assert len(left) == len(right) == n
        for residue, lword in left.items():
            value = residue * offset % p
            # All chart values have a large prime factor in their order.
            assert pow(value, order // lower_order_factor, p) != 1
            for i, j in laws:
                if not i:
                    assert value != 1
                    continue
                trials += 1
                t = pow(value, i, p)  # inverse when i=-1, identity when i=1
                other = pow(t, j, p) * pow(offset, -1, p) % p
                if other not in right or other != residue:
                    continue
                # Verify existence in the *original* control matrix too.
                raw = pow(value, pow(a, -1, order), p)
                assert pow(raw, b, p) == other * offset % p
                rword = right[other]
                word = tuple(sorted((lword, rword)))
                assert sum(c * pow(omega, k, p) for k, c in word) % p == 0
                assert sum(c * c for _, c in word) == 5
                outputs.add(word)
    crosscheck_below_five(n, p, omega)
    assert len(outputs) == 2 * n
    return {'original_prime': p, 'bits': p.bit_length(), 'largest_written_exponent':
            max(h for _, _, h in edges), 'cycle_exponents': labels,
            'full_group_width_one': False, 'small_divisor_probes': probes,
            'rough_gcd_tests': rough_gcds,
            'candidate_laws': sorted(laws), 'catalog_lookups': trials,
            'minima_returned': len(outputs), 'certified_minimum': 5,
            'prime_dividing_every_winning_order': lower_order_factor}


if __name__ == '__main__':
    print('Exhaustive small comparisons:', small_checks())
    print('Two-control exhaustive comparisons:', two_control_checks())
    print(native())
