"""Acquire two translation controls of an affine conductor mirror on the native (8,17,3) input.

The raw rational controls describe alpha=(t1-C*t2)+(t2-H)*Y. Integral
admissibility makes both re-centered coefficients integral, and this unimodular
change then makes both controls integral. Only their residues are used before
the homogeneous slice. The physical alpha has small height on this fixture.

Only python-flint is required. The finite child CVPs use exact integer ball searches.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt

from flint import fmpq_poly, fmpz_mat

N, M, P, OMEGA = 8, 4, 17, 3
ETA = OMEGA**2 % P
SHEAR = 2**193 + 57
SHIFT = 2**167 + 123
Y = fmpq_poly([0, 1])
MOD = Y**M + 1
ZERO = (0,) * M
STATS = Counter()


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def norm(u):
    return dot(u, u)


def residue(u):
    return sum(v * pow(ETA, j, P) for j, v in enumerate(u)) % P


def rows(mat):
    return [tuple(map(int, row)) for row in mat.tolist()]


def rotate(u, j):
    return tuple(-a for a in u[M - j :]) + u[: M - j] if j else u


def unit(j, coefficient=1):
    return tuple(coefficient if i == j else 0 for i in range(M))


def native_cap():
    powers = [pow(OMEGA, j, P) for j in range(N)]
    lattice = [[0] * N for _ in range(N)]
    lattice[0][0] = P
    for j in range(1, N):
        lattice[j][0], lattice[j][j] = -powers[j], 1
    return min(
        map(norm, rows(fmpz_mat(lattice).lll(delta=0.75, eta=0.51, gram="exact")))
    )


def homogeneous_basis(beta, ell, scale):
    # Physical rows are (2a, b, scale*k). The S-module has 2a+Xb in P
    # and b = beta*k modulo the full ell*S. Free slots give an explicit basis.
    lattice = []
    for j in range(M):
        a = unit(j, 2 * P if not j else 2)
        if j:
            a = (-2 * pow(ETA, j, P), *a[1:])
        lattice.append((*a, *ZERO, *ZERO))
    for j in range(2 * M):
        b = unit(j, ell) if j < M else rotate(beta, j - M)
        k = ZERO if j < M else unit(j - M, scale)
        a0 = -OMEGA * residue(b) * pow(2, -1, P) % P
        lattice.append((2 * a0, 0, 0, 0, *b, *k))
    hnf = fmpz_mat(lattice).hnf()
    assert abs(int(hnf.det())) == 2**M * P * ell**M * scale**M
    return rows(hnf.lll(delta=0.75, eta=0.51, gram="exact"))


def gs(data):
    orth, diag, mu = [], [], []
    for row in data:
        z, coord = list(row), []
        for prev, sq in zip(orth, diag):
            c = Fraction(dot(row, prev), sq)
            z = [x - c * y for x, y in zip(z, prev)]
            coord.append(c)
        orth.append(z)
        diag.append(norm(z))
        mu.append(coord)
    return diag, mu


def prefix_ball(data, diag, mu, cap):
    digits = [0] * len(data)

    def extend(i, left):
        STATS["fallback_nodes"] += 1
        if i < 0:
            if any(digits):
                yield tuple(dot(digits, column) for column in zip(*data))
            return
        center = sum(
            (digits[h] * mu[h][i] for h in range(i + 1, len(data))), Fraction(0)
        )
        squared_limit = left * center.denominator**2 / diag[i]
        bound = isqrt(squared_limit.numerator // squared_limit.denominator)
        lo = -((bound + center.numerator) // center.denominator)
        hi = (bound - center.numerator) // center.denominator
        for digit in range(lo, hi + 1):
            digits[i] = digit
            yield from extend(i - 1, left - diag[i] * (digit + center) ** 2)

    yield from extend(len(data) - 1, Fraction(cap))


def projection(row, scale):
    b = fmpq_poly(list(row[M : 2 * M]))
    k = fmpq_poly([c // scale for c in row[2 * M :]])
    return b, k


def affine_slice(generators, scale):
    """Return projective rank 0/1/2 and, when present, its unique k=1 reading."""
    pivot = None
    for row in generators:
        b, k = projection(row, scale)
        if not b and not k:
            continue
        if pivot is None:
            pivot = b, k
        elif (b * pivot[1] - k * pivot[0]) % MOD:
            return 2, None
    if pivot is None:
        return 0, None
    b, k = pivot
    if not k:
        return 1, None
    gcd, inverse, _ = k.xgcd(MOD)
    assert gcd == 1
    return 1, b * inverse % MOD


def recover(ell, scale, augcap):
    controls = set()
    for t1, t2 in product(range(ell), repeat=2):
        beta = (t1 - SHEAR * t2) % ell, (t2 - SHIFT) % ell, 0, 0
        data = homogeneous_basis(beta, ell, scale)
        diag, mu = gs(data)
        keep = 1 + max(
            (i for i, value in enumerate(diag) if value <= augcap), default=-1
        )
        rank, reading = affine_slice(data[:keep], scale)
        STATS["GS_labels"] += 1
        if rank > 1:
            # A long last GS direction is excluded; price the remaining prefix
            # literally on this finite input if its row span is too large.
            STATS["fallback_labels"] += 1
            rank, reading = affine_slice(
                prefix_ball(data[:keep], diag, mu, augcap), scale
            )
        assert rank <= 1
        if reading is not None and reading.denom() == 1 and reading.degree() <= 1:
            alpha = tuple(int(reading[j]) for j in range(M))
            assert all((a - b) % ell == 0 for a, b in zip(alpha, beta))
            raw2 = alpha[1] + SHIFT
            raw1 = alpha[0] + SHEAR * raw2
            assert raw1 % ell == t1 and raw2 % ell == t2
            controls.add(alpha)
    return controls


@lru_cache(None)
def closest(center_twice, target, forbid=()):
    """All nearest integral quartet words at the named residue, with optional exclusions."""
    STATS["cvps"] += 1
    seed = (target, 0, 0, 0)
    while seed in forbid:
        seed = (seed[0] + P, *seed[1:])
    best = sum((2 * x - c) ** 2 for x, c in zip(seed, center_twice))
    best_points, word = [], [0] * M

    def visit(i, used):
        nonlocal best, best_points
        STATS["cvp_nodes"] += 1
        if i == M:
            point = tuple(word)
            if point not in forbid and residue(point) == target:
                if used < best:
                    best, best_points = used, []
                if used == best:
                    best_points.append(point)
            return
        c, radius = center_twice[i], isqrt(best - used)
        for value in range(-((radius - c) // 2), (c + radius) // 2 + 1):
            cost = used + (2 * value - c) ** 2
            if cost <= best:
                word[i] = value
                visit(i + 1, cost)

    visit(0, 0)
    assert best_points
    return best, best_points


def native_word(a, b):
    assert (residue(a) + OMEGA * residue(b)) % P == 0
    return tuple(v for pair in zip(a, b) for v in pair)


def price_mirror(alpha, sum_cap):
    key = residue(alpha) * pow(2, -1, P) % P
    even = -OMEGA * key % P
    cost_a, lifts_a = closest(ZERO, even)
    if cost_a + norm(alpha) > sum_cap:
        return None
    midpoint_twice = native_word(tuple(2 * a for a in lifts_a[0]), alpha)
    assert norm(midpoint_twice) <= sum_cap and midpoint_twice[1::2] == alpha
    # S(x)=sigma(x)+X*alpha. Both native checks split into these two residues.
    # For residue zero separate a != 0 from a=0, when b cannot be 0 or alpha.
    if key:
        cases = [(cost_a, lifts_a, ())]
    else:
        na, nonzero = closest(ZERO, 0, (ZERO,))
        cases = [(na, nonzero, ()), (0, [ZERO], tuple(sorted({ZERO, alpha})))]
    ordinary, average_four, result = None, None, None
    for ca, aa, forbidden in cases:
        cb, _ = closest(ZERO, key, forbidden)
        physical = (ca + cb) // 4
        ordinary = physical if ordinary is None else min(ordinary, physical)
        centered, bb = closest(alpha, key, forbidden)
        total = ca + norm(alpha) + centered
        for a, b in product(aa, bb):
            x = native_word(a, b)
            y = native_word(a, tuple(c - v for c, v in zip(alpha, b)))
            assert any(x) and any(y) and total == 2 * (norm(x) + norm(y))
            candidate = min(norm(x), norm(y)), max(norm(x), norm(y)), x, y
            if average_four is None or (total, candidate) < (average_four, result):
                average_four, result = total, candidate
    return ordinary, average_four, result, midpoint_twice


def audit(cap):
    hist = Counter()
    for word in product(range(-isqrt(cap), isqrt(cap) + 1), repeat=N):
        e = norm(word)
        if 0 < e <= cap and (residue(word[::2]) + OMEGA * residue(word[1::2])) % P == 0:
            hist[e] += 1
    return hist


def run():
    cap = native_cap()
    sum_cap = 2 * (2 * cap + 1)
    scale = 3
    augcap = sum_cap + scale**2
    # Full-rank determinant obstruction and, for explicit rank verification,
    # every affordable nonzero k-pair determinant has root norm <= augcap/scale.
    ell = 11
    assert (2**M * P * ell**M * scale**M) ** 2 > augcap ** (3 * M)
    assert ell * scale > augcap and P % ell
    controls = recover(ell, scale, augcap)
    prices = {}
    for alpha in sorted(controls):
        row = price_mirror(alpha, sum_cap)
        if row is not None:
            prices[alpha] = row
    mixed = [
        (r[1], r[2], a, r)
        for a, r in prices.items()
        if a[0] * a[1] and r[2][2] != r[2][3]
    ]
    best_avg, pair, alpha, row = min(mixed)
    assert row[0] == cap == pair[0] == pair[1]
    assert best_avg == 4 * cap
    histogram = audit(cap)
    assert histogram == {3: 32}
    print(
        f"native n={N} p={P} omega={OMEGA} cap={cap}; ell={ell} augmented cap={augcap}"
    )
    print(
        f"full-ring labels {ell**2}; translated integral slices {len(controls)}; "
        f"bounded native doubled midpoints {len(prices)}; distinct-mate mixed shifts {len(mixed)}"
    )
    print(
        f"mixed shift {alpha}; one bounded doubled midpoint {row[3]}; "
        f"paired energies {pair[:2]}; endpoints {pair[2:]}"
    )
    raw2 = alpha[1] + SHIFT
    raw1 = alpha[0] + SHEAR * raw2
    assert raw1 - SHEAR * raw2 == alpha[0] and raw2 - SHIFT == alpha[1]
    print(
        f"recovered raw parameter bit lengths {(raw1.bit_length(), raw2.bit_length())}; "
        f"direct physical coefficient box has {(2 * isqrt(sum_cap) + 1) ** 2} entries"
    )
    print(
        f"ordinary child squared costs {norm(pair[2][::2])} and {norm(pair[2][1::2])}; "
        f"centered child costs times four {4 * norm(pair[2][::2])} and "
        f"{sum((2 * b - d) ** 2 for d, b in zip(alpha, pair[2][1::2]))}; offset {norm(alpha)}"
    )
    print(f"stats {dict(STATS)}; original shell {dict(histogram)}")


if __name__ == "__main__":
    run()
