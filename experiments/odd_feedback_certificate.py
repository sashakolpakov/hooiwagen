"""Exact half-coset certificates from the failed native evaluation of 1.

The two named inputs use p=(3**n+1)/2. The scan takes the least native
root at every other eligible prime up to 257 in degree four. An unresolved
certificate is reported. The small-degree reference runs after the pricing.
The scan cap was raised from seven to nine during development.
Requires python-flint.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpz_mat

from folded_anchor_windows import energy, evaluate
from odd_phase_digit_windows import monomial, multiply


def conjugate(word):
    return (word[0],) + tuple(-v for v in reversed(word[1:]))


def half_chart(n, p, omega):
    assert pow(omega, n, p) == p - 1
    failed = evaluate(monomial(n, 0), omega, p)
    t = (p // 2) * pow(failed, -1, p) % p
    # odd_row = 2p e; all coordinates of e lie strictly between -1/2 and 1/2.
    odd_row = tuple(2 * ((t * pow(omega, i, p)) % p) - p for i in range(n))
    numerator = conjugate(odd_row)
    rows = [multiply(numerator, monomial(n, j)) for j in range(n)]
    for j, row in enumerate(rows):
        for k, value in enumerate(row):
            assert value % 2 == 1
            assert value % p == 2 * t * pow(omega, j - k, p) % p
    # These basis checks give h integral iff f is native, and then every
    # entry of h has parity q(f). In general c*h must still be integral.
    inverse = fmpz_mat(rows).inv().tolist()[0]
    c = tuple(Fraction(p * int(a.numerator), int(a.denominator)) for a in inverse)
    assert multiply(numerator, c) == (p,) + (0,) * (n - 1)
    gram = multiply(c, conjugate(c))
    assert conjugate(gram) == gram and gram[n // 2] == 0
    terms = [(j, abs(gram[j]), -1 if gram[j] > 0 else 1)
             for j in range(1, n // 2) if gram[j]]
    eta = gram[0] - 2 * sum(beta for _, beta, _ in terms)
    rebuilt = [Fraction(0)] * n
    rebuilt[0] = eta
    for j, beta, sign in terms:
        rebuilt[0] += 2 * beta
        rebuilt[j] -= sign * beta
        rebuilt[n - j] += sign * beta
    assert tuple(rebuilt) == gram
    return c, eta, terms


def physical(c, h, p, omega):
    candidate = multiply(c, h)
    if any(x.denominator != 1 for x in candidate):
        return None
    f = tuple(map(int, candidate))
    assert evaluate(f, omega, p) == 0 and energy(f) % 2 == h[0] % 2
    return f


def wall_words(n, lag, sign, limit):
    """Choose wall sites and one initial sign per signed lag cycle."""
    cycles = gcd(n, lag)
    for count in range(cycles, min(n, limit) + 1, 2):
        for chosen in combinations(range(n), count):
            walls = set(chosen)
            for initial in product((-1, 1), repeat=cycles):
                word = [0] * n
                for start, first in enumerate(initial):
                    i, value = start, first
                    while True:
                        word[i] = value
                        j = (i + lag) % n
                        value *= sign * (-1 if i + lag >= n else 1)
                        if j in walls:
                            value = -value
                        i = j
                        if i == start:
                            break
                    if value != first:
                        break
                else:
                    yield tuple(word)


def odd_price(n, p, omega, c, eta, terms, cap):
    """List every odd native word through cap when the magnitude gate passes."""
    if eta <= 0 or not terms:
        return "unpriced metric", set(), 0
    mandatory = sum(4 * gcd(n, j) * beta for j, beta, _ in terms)
    lower = n * eta + mandatory
    if lower > cap:
        return "empty", set(), 0
    if lower + 16 * eta <= cap:
        return "unpriced magnitudes", set(), 0
    # All entries are odd. A magnitude of 3 costs eight extra unary units,
    # and 5 costs 24. At most one coordinate can have magnitude 3 here.
    # Each twisted cycle necessarily has a sign wall of cost at least 4.
    exceptional_sites = [None]
    if lower + 8 * eta <= cap:
        exceptional_sites.extend(range(n))
    options = []
    for j, beta, sign in terms:
        allowance = cap - lower + 4 * gcd(n, j) * beta
        options.append((allowance // (4 * beta), j, sign))
    limit, lag, sign = min(options)
    found = set()
    tested = 0
    for signs in wall_words(n, lag, sign, limit):
        for site in exceptional_sites:
            h = list(signs)
            if site is not None:
                h[site] *= 3
            tested += 1
            f = physical(c, h, p, omega)
            if f is not None and energy(f) <= cap:
                found.add(f)
    return "listed", found, tested


def reference(n, p, omega, cap):
    bound = isqrt(cap)
    return {f for f in product(range(-bound, bound + 1), repeat=n)
            if 0 < energy(f) <= cap and evaluate(f, omega, p) == 0}


def small_even_price(n, p, omega, c, eta, cap):
    """For h=2z, the unary bound can leave only ternary z of weight <=3."""
    if eta <= 0 or cap // (4 * eta) > 3:
        return None, 0
    found = set()
    tested = 0
    for weight in range(1, min(n, cap // (4 * eta)) + 1):
        for support in combinations(range(n), weight):
            for signs in product((-1, 1), repeat=weight):
                h = [0] * n
                for j, sign in zip(support, signs):
                    h[j] = 2 * sign
                f = physical(c, h, p, omega)
                tested += 1
                if f is not None and energy(f) <= cap:
                    found.add(f)
    return found, tested


def engineered(n):
    a = 3
    p = (a**n + 1) // 2
    c, eta, terms = half_chart(n, p, a)
    assert eta == 1 and terms == [(1, Fraction(3, 4), 1)]
    expected = tuple(Fraction(a * u - v, 2)
                     for u, v in zip(monomial(n, -1), monomial(n, 0)))
    assert c == expected
    # All-even or all-odd h have this integral lattice basis. Its image
    # lies in P; determinant p proves equality of the entire two lattices.
    common_parity = [(1,) * n] + [tuple(2 * a for a in monomial(n, j))
                                 for j in range(1, n)]
    basis = [physical(c, h, p, a) for h in common_parity]
    assert None not in basis and abs(fmpz_mat(basis).det()) == p
    # Input-derived cap from an odd chart word, whose lift was verified above.
    cap = energy(basis[0])
    status, odd, tested = odd_price(n, p, a, c, eta, terms, cap)
    assert status == "listed" and len(odd) == tested == 2 * n
    assert all(energy(f) == n + 3 for f in odd)
    # h=2z. Each nonzero signed difference (1-sign*X^j)z has even
    # coefficient sum and positive energy, hence energy at least two.
    lower_even = 4 * eta + 8 * sum(beta for _, beta, _ in terms)
    even = physical(c, tuple(2 * a for a in monomial(n, 0)), p, a)
    assert energy(even) == lower_even == 10
    if n == 4:
        all_short = reference(n, p, a, 10)
        assert {f for f in all_short if energy(f) % 2} == odd
        assert min(energy(f) for f in all_short if energy(f) % 2 == 0) == lower_even
    print(f"n={n} p={p} omega={a}: odd minimum {cap} ({tested} one-wall lifts), "
          f"even minimum {lower_even}, full minimum {min(cap, lower_even)}")


def scan():
    n, cap = 4, 9
    excluded = {(a**n + 1) // 2 for a in range(3, 1 + isqrt(2 * 257), 2)
                if a**n < 2 * 257}
    counts = Counter()
    listed = []
    trials = 0
    for p in range(2 * n + 1, 258, 2 * n):
        if p in excluded or any(p % k == 0 for k in range(2, isqrt(p) + 1)):
            continue
        omega = next(a for a in range(2, p) if pow(a, n, p) == p - 1)
        c, eta, terms = half_chart(n, p, omega)
        status, words, tested = odd_price(n, p, omega, c, eta, terms, cap)
        counts[status] += 1
        trials += tested
        even, even_trials = (small_even_price(n, p, omega, c, eta, cap)
                             if words else (None, 0))
        actual = reference(n, p, omega, cap)
        if status in ("empty", "listed"):
            assert words == {f for f in actual if energy(f) % 2}
        if even is not None:
            assert even == {f for f in actual if energy(f) % 2 == 0}
        if words:
            listed.append((p, omega, len(words), even_trials,
                           min(map(energy, words | even)) if even is not None else None))
    assert listed and counts["unpriced metric"]
    print(f"degree-four scan through p=257 at odd cap {cap}: "
          f"{dict(counts)}, {trials} odd chart trials; "
          f"(p, root, odd hits, even trials, certified minimum) {listed}")


if __name__ == "__main__":
    engineered(4)
    engineered(16)
    scan()
