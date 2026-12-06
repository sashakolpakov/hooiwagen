"""Price left halves through energy three in two auxiliary ideals and one native coset."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt, prod

from folded_anchor_windows import energy, evaluate
from native_relative_mode_agreement import first_shell_audit


def split_panel(degree):
    primes = []
    for j in range(1, 5):
        q = 1 + 2 * degree * j
        if all(q % d for d in range(2, isqrt(q) + 1)):
            roots = [a for a in range(1, q) if pow(a, degree, q) == q - 1]
            assert len(roots) == degree
            primes.append((q, roots))
    return primes


def crt_columns(primes):
    modulus = prod(primes)
    columns = []
    for p in primes:
        rest = modulus // p
        columns.append(rest * pow(rest, -1, p) % modulus)
    return modulus, columns


def price_left(degree, roots, primes, target, modulus, crt, work):
    # All names encode the simultaneous residue, including the original prime.
    site = [sum(c * pow(r, i, p) for c, r, p in zip(crt, roots, primes)) % modulus
            for i in range(degree)]
    digits = [(i, sign, sign * x % modulus)
              for i, x in enumerate(site) for sign in (-1, 1)]
    single = defaultdict(list)
    pairs = defaultdict(list)
    for i, sign, label in digits:
        single[label].append((i, sign))
    for (i, a, x), (j, b, y) in combinations(digits, 2):
        if i != j:
            pairs[(x + y) % modulus].append(((i, a), (j, b)))
    work['single entries'] += len(digits)
    work['pair entries'] += 2 * degree * (degree - 1)
    work['target lookups'] += 2 + len(digits)
    supports = [(term,) for term in single.get(target, ())]
    supports.extend(pairs.get(target, ()))
    for k, c, label in digits:
        for first, second in pairs.get((target - label) % modulus, ()):
            # The unique representation uses the largest index as the singleton.
            if second[0] < k:
                supports.append((first, second, (k, c)))
    assert target != 0
    for support in supports:
        left = [0] * degree
        for i, a in support:
            left[i] = a
        yield tuple(left)


def five_tilted_energy(left, j):
    shifted = [0] * len(left)
    for i, value in enumerate(left):
        k = (i + j) % len(left)
        shifted[k] = -value if i + j >= len(left) else value
    return sum((3 * a - b) ** 2 for a, b in zip(left, shifted)) + 25


def first_split_prime(degree, p, omega, prime, roots):
    """Try all roots at just one auxiliary prime and every signed cross lag."""
    primes = (p, prime)
    modulus, crt = crt_columns(primes)
    target = -omega * crt[0] % modulus
    root_power = modulus * (3 ** degree + 1)
    # For u=3-Y^j and t=1/5, G_A>12/5. The mixed-child bound exceeds 37/8.
    assert prime * 3 ** (degree // 2) > 4 ** (degree // 2)
    work = Counter()
    accepted = set()
    for root in roots:
        work['charts'] += 1
        for left in price_left(degree, (omega * omega % p, root), primes, target, modulus, crt, work):
            work['matching records'] += 1
            for j in range(1, degree, 2):
                filtered = [3 * a for a in left]
                for i, a in enumerate(left):
                    sign = 1 if i + j < degree else -1
                    filtered[(i + j) % degree] -= sign * a
                diagonal = 4 * (energy(filtered) + 25)
                for k in range(2 * degree):
                    correlation = filtered[k] if k < degree else -filtered[k - degree]
                    score = diagonal - 15 * correlation  # 20 times Q
                    work['metrics'] += 1
                    if ((score * 125 * 8) ** degree < (20 * 206) ** degree
                            * 55 ** (degree // 2) * root_power and
                            score * 125 * 8 < 20 * 206 * 37):
                        accepted.add((root, left))
    print('one-prime work', dict(work), 'surviving words', len(accepted))
    return accepted


def run():
    n, p, omega = 64, 67073, 1266
    degree = n // 2
    theta = omega * omega % p
    assert pow(omega, n, p) == p - 1
    (q1, roots1), (q2, roots2) = split_panel(degree)
    assert (q1, q2) == (193, 257)
    primes = (p, q1, q2)
    modulus, crt = crt_columns(primes)
    target = -omega * crt[0] % modulus
    threshold = (206 * 5) ** degree * q1 * q2 * (3 ** degree + 1) * p
    # t=3/5 and rho=1/4. The 64 signed rotations supply all cross terms.
    cross_threshold = (206 * 30) ** degree * 15 ** (degree // 2) * q1 * q2 * p
    assert p * 15 ** (degree // 2) < 6 ** degree
    work = Counter()
    inserted = {}
    cross_lags = {}
    outputs = set()
    right = (1,) + (0,) * (degree - 1)
    passing = set()
    for r, s in product(roots1, roots2):
        work['charts'] += 1
        for left in price_left(degree, (theta, r, s), primes, target, modulus, crt, work):
            assert (evaluate(left, theta, p) + omega) % p == 0
            assert evaluate(left, r, q1) == evaluate(left, s, q2) == 0
            physical = tuple(c for pair in zip(left, right) for c in pair)
            assert evaluate(physical, omega, p) == 0 and energy(physical) <= 4
            outputs.add(physical)
            work['matching records'] += 1
            passed = []
            for j in range(1, degree, 2):
                weight = five_tilted_energy(left, j)
                work['tilts'] += 1
                if (125 * weight) ** degree < threshold:
                    passed.append((j, weight))
            inserted[r, s, physical] = passed
            if passed:
                passing.add(physical)
            cross_passed = []
            for j in range(2 * degree):
                correlation = left[j] if j < degree else -left[j - degree]
                cost_times_thirty = 18 * energy(left) + 50 - 15 * correlation
                work['cross terms'] += 1
                if (125 * 4 * cost_times_thirty) ** degree < cross_threshold:
                    cross_passed.append((j, cost_times_thirty))
            print('roots', (r, s), 'signed left sites',
                  [(i, a) for i, a in enumerate(left) if a], 'passing (lag, five times energy)', passed,
                  'passing (signed cross lag, thirty times energy)', cross_passed)
            cross_lags[r, s, physical] = cross_passed
    print('work', dict(work), 'distinct native words', len(outputs), 'distinct passing', len(passing))
    one_prime = first_split_prime(degree, p, omega, q1, roots1)
    checked, minima = first_shell_audit(n, p, omega)
    assert checked == 341504 and len(minima) == 128
    direct = {(r, s, word) for word in minima if word[1::2] == right
              for r in roots1 if not evaluate(word[::2], r, q1)
              for s in roots2 if not evaluate(word[::2], s, q2)}
    assert set(inserted) == direct
    assert len(direct) == len(passing) == 1
    ((r, s, word), lags), = inserted.items()
    assert (r, s) == (160, 246) and lags == [(9, 49), (19, 49)]
    assert cross_lags[r, s, word] == [(34, 89), (44, 89), (53, 89)]
    assert one_prime == {(160, word[::2])}
    assert [(i, a) for i, a in enumerate(word) if a] == [(1, 1), (4, -1), (24, -1), (42, -1)]
    print('audit', checked, 'nonzero words below four excluded,', len(minima), 'global minima')


if __name__ == '__main__':
    run()
