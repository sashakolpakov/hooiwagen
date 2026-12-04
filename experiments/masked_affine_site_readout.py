"""Recover both physical evaluations from unlabeled five-probe projectivities."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from random import Random

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_mat
from translated_phase_probes import evaluate, stable_base

N, RADIX, CAP = 16, 44, 4
P = RADIX**N + 1
FIELD = fmpz_mod_ctx(P)
BATCH = 15
BOUND = 16


def crt_coefficients(readings):
    """Inverse Fourier transform at the primitive 32nd roots."""
    inverse_n = pow(N, -1, P)
    assert len(readings) == N
    return [
        sum(value * pow(u, -j, P) for u, value in readings.items()) * inverse_n % P
        for j in range(N)
    ]


def projective(num, den):
    if den % P:
        return (num * pow(den, -1, P) % P, 1)
    assert num % P
    return (1, 0)


def build_observations(target, fixture_winner, rng):
    exponents = range(1, N, 2)
    roots = {e: pow(RADIX, e, P) for e in exponents}
    cubic = {e: [rng.randrange(P) for _ in range(4)] for e in exponents}
    assert all(params[1] for params in cubic.values())
    menus = {}
    for e in exponents:
        menus[e] = [[rng.randrange(P) for _ in range(4)] for _ in range(2)]
        assert all((a * d - b * c) % P for a, b, c, d in menus[e])
    observations = {e: [] for e in exponents if e != 1}
    query_heights = []
    for t in range(BATCH):
        readings = {}
        for e, u in roots.items():
            a0, a1, b0, b1 = cubic[e]
            readings[u] = (a0 + a1 * t) % P
            readings[-u % P] = (b0 + b1 * t + t**3) % P
        center, common_den = stable_base(target, CAP, crt_coefficients(readings), P)
        query_heights.append(common_den.bit_length())
        assert all(evaluate(center, u, P) == value for u, value in readings.items())
        assert sum((a - b) ** 2 for a, b in zip(fixture_winner, center)) < CAP
        for e, site_observations in observations.items():
            u = roots[e]
            a, b = readings[u], readings[-u % P]
            x = (evaluate(fixture_winner, u, P) - a) % P
            y = (evaluate(fixture_winner, -u, P) - b) % P
            q0, q1, q2, q3 = menus[e][(t + e // 2) % 2]
            label = projective(q0 * x + q1 * y, q2 * x + q3 * y)
            noise = (rng.randrange(P), 1)
            assert noise != label
            # Site-specific corruptions and one extra unlabelled alternative.
            if (t + e) % BATCH in (0, 1):
                symbols = (noise,)
            elif (t + e) % BATCH == 2:
                symbols = tuple(sorted((noise, label)))
            else:
                symbols = (label,)
            site_observations.append((a, b, symbols))
    return observations, max(query_heights)


def fit_five(rows):
    echelon, rank = fmpz_mod_mat(rows, FIELD).rref()
    if rank != 5:
        return None
    eqs = [[int(v) for v in row] for row in echelon.tolist()]
    pivots = [next(j for j, v in enumerate(row) if v) for row in eqs]
    free = next(j for j in range(6) if j not in pivots)
    vec = [0] * 6
    vec[free] = 1
    for j, row in zip(pivots, eqs):
        vec[j] = -row[free] % P
    a, b, c, d, e, f = vec
    det = (a * e - b * d) % P
    if not det:
        return None
    inv = pow(det, -1, P)
    # Both affine linear forms vanish at the recovered physical pair.
    return ((b * f - c * e) * inv % P, (c * d - a * f) * inv % P)


def site_candidates(obs):
    labeled_rows = [
        [
            (den * a % P, den * b % P, den, -num * a % P, -num * b % P, -num % P)
            for num, den in symbols
        ]
        for a, b, symbols in obs
    ]
    candidates = Counter()
    calls = 0
    for starts in combinations(range(len(obs)), 5):
        for rows in product(*(labeled_rows[s] for s in starts)):
            calls += 1
            candidate = fit_five(rows)
            if candidate is not None:
                candidates[candidate] += 1
    return candidates, calls


def decode_absolute(exponent, value, rounded):
    """On p=44^n+1, each site permutes/signs the small base-44 digits of z."""
    r = pow(RADIX, exponent, P)
    integer = (value - evaluate(rounded, r, P)) % P
    if 2 * integer > P:
        integer -= P
    digits = []
    for _ in range(N):
        digit = integer % RADIX
        if 2 * digit > RADIX:
            digit -= RADIX
        if digit * digit > BOUND:
            return None
        digits.append(digit)
        integer = (integer - digit) // RADIX
    if integer:
        return None
    z = [
        digits[(j * exponent) % N] * (-1 if (j * exponent // N) % 2 else 1)
        for j in range(N)
    ]
    if sum(v * v for v in z) > BOUND:
        return None
    word = tuple(h + v for h, v in zip(rounded, z))
    assert evaluate(word, r, P) == value
    return word


def run():
    assert fmpz(P).is_prime()
    target = [Fraction(0)] * N
    target[:5] = [
        RADIX + Fraction(4, 7),
        -2,
        Fraction(3, 5),
        Fraction(P, (1 << 321) + 1),
        Fraction(1, P**4),
    ]
    wanted = (RADIX, -1) + (0,) * (N - 2)
    rounded = list(map(round, target))
    observations, query_bits = build_observations(target, wanted, Random(61931))
    hits = set()
    calls = readouts = 0
    stats = []
    for exponent, obs in observations.items():
        candidates, tried = site_candidates(obs)
        calls += tried
        expected = (
            evaluate(wanted, pow(RADIX, exponent, P), P),
            evaluate(wanted, -pow(RADIX, exponent, P), P),
        )
        assert expected in candidates
        stats.append((exponent, len(candidates), candidates[expected]))
        for pair in candidates:
            readouts += 1
            x = decode_absolute(exponent, pair[0], rounded)
            if x is None or evaluate(x, -pow(RADIX, exponent, P), P) != pair[1]:
                continue
            if (
                evaluate(x, RADIX, P) == 0
                and sum((a - b) ** 2 for a, b in zip(x, target)) <= CAP
            ):
                hits.add(x)
    distance = sum((a - b) ** 2 for a, b in zip(wanted, target))
    assert hits == {wanted} and distance < CAP
    # P=(44-X)R by equal indices; its nonzero words have length >=43.
    assert (RADIX - 1) ** 2 > 4 * CAP
    print(
        "n, p, target bits, largest probe denominator bits",
        N,
        P,
        max(Fraction(t).denominator.bit_length() for t in target),
        query_bits,
    )
    print(
        "stable queries, unrelated menus per site, sites", BATCH, 2, len(observations)
    )
    print("(exponent, distinct candidate pairs, five-subsets for true pair)", stats)
    print(
        "five-row systems, distinct pairs decoded, verified original words",
        calls,
        readouts,
        len(hits),
    )
    print("closest native word", wanted)
    print("squared distance = 1+(4/7)^2+(3/5)^2+(p/(2^321+1))^2+1/p^8")


if __name__ == "__main__":
    run()
