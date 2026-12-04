"""Exact finite tests of skew determinants on native sign switches and rational rank cuts."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd
from random import Random

from flint import fmpz_mat
from native_syndrome_spectral_cut import (
    AffineBall,
    energy,
    evaluate,
    native_basis,
    reduce_rows,
)


def shift(u, power):
    """Multiply by Y^power modulo Y^m+1."""
    m = len(u)
    result = [0] * m
    for j, x in enumerate(u):
        carry, i = divmod(j + power, m)
        result[i] = -x if carry % 2 else x
    return result


def conjugate(u, r):
    m = len(u)
    result = [0] * m
    for j, x in enumerate(u):
        carry, i = divmod(j * r, m)
        result[i] = -x if carry % 2 else x
    return result


def rows_for_skew(u, r):
    # Column image, stored as a row for each input monomial.
    su = conjugate(u, r)
    return [
        [a - b for a, b in zip(shift(u, r * j), shift(su, j))] for j in range(len(u))
    ]


def determinant(u, v, r):
    return tuple(
        sum(a * b for a, b in zip(v, col)) for col in zip(*rows_for_skew(u, r))
    )


def native_case(m, p, theta):
    P = native_basis(m, p, theta)
    cap = min(map(energy, reduce_rows(P, 0.99)))
    points = [v for v in AffineBall(P).points([0] * m, cap) if any(v)]
    mu = min(map(energy, points))
    # This audit uses supplied shortest-word magnitudes; preserve that distinction.
    f = max(
        (v for v in points if energy(v) == mu), key=lambda v: (sum(map(bool, v)), v)
    )
    sites = [j for j, a in enumerate(f) if a]
    # Differences of binary subset sums of proper subwords, up to sign.
    diffs = []
    for k in range(1, len(sites)):
        for support in combinations(sites, k):
            for signs in product((-1, 1), repeat=k - 1):
                u = [0] * m
                for j, sign in zip(support, (1, *signs)):
                    u[j] = abs(f[j]) * sign
                assert evaluate(u, theta, p) != 0
                diffs.append(tuple(u))
    counts = Counter()
    example = None
    for r in range(3, 2 * m, 2):
        by_slope = defaultdict(list)
        for u in diffs:
            u0 = evaluate(u, theta, p)
            u1 = evaluate(u, pow(theta, r, p), p)
            slope = u1 * pow(u0, -1, p) % p
            by_slope[slope].append(u)
        for slope, group in by_slope.items():
            for u, v in combinations(group, 2):
                det = determinant(u, v, r)
                assert evaluate(det, theta, p) == 0 and fmpz_mat([u, v]).rank() == 2
                if any(det):
                    assert energy(det) >= mu
                    counts["nonzero_native"] += 1
                    if example is None or energy(det) < example[0]:
                        example = (energy(det), r, slope, u, v, det)
                else:
                    # Independently divide in the power basis and check the
                    # characteristic-zero fixed-field alternative directly.
                    mul_u = fmpz_mat([shift(u, j) for j in range(m)])
                    quotient = (fmpz_mat([v]) * mul_u.inv()).tolist()[0]
                    assert conjugate(quotient, r) == quotient
                    counts["fixed_quotient"] += 1
    assert counts["nonzero_native"] and counts["fixed_quotient"]
    print(
        dict(
            m=m,
            p=p,
            theta=theta,
            minimum=mu,
            supplied=f,
            proper_differences=len(diffs),
            **counts,
            least_nonzero=example,
        )
    )


def rank_audit():
    rng = Random(480317)
    counts = Counter()
    for m in (8, 16):
        # Include mod-4 sign types, all nonidentity odd automorphisms, and u
        # on one site, a fixed-ring coset, or a general multi-site support.
        for r in range(3, 2 * m, 2):
            D = 2 * m // gcd(r - 1, 2 * m)
            for attempt in range(15):
                step = (1, D, m)[attempt % 3]
                pick = rng.randrange(min(m, step))
                u = [
                    rng.choice((-2, -1, 1, 2)) if i % step == pick else 0
                    for i in range(m)
                ]
                rows = rows_for_skew(u, r)
                if m == 8:
                    subsets = (
                        tuple(j for j in range(m) if mask >> j & 1)
                        for mask in range(1, 1 << m)
                    )
                else:
                    subsets = [
                        tuple(sorted(rng.sample(range(m), rng.randrange(1, m + 1))))
                        for _ in range(48)
                    ]
                    chosen = [j for j in range(m) if j % D == pick % D]
                    subsets.extend(
                        (tuple(chosen), tuple(sorted(set(chosen + [rng.randrange(m)]))))
                    )
                for sites in subsets:
                    s = len(sites)
                    H = fmpz_mat([rows[j] for j in sites]).rank()
                    if r % 4 == 1:
                        counts["plus_checks"] += 1
                        if s > 2 * H:
                            outside = s - max(Counter(j % D for j in sites).values())
                            assert outside <= H, (m, r, u, sites, H)
                            counts["majority_trigger"] += 1
                            counts["positive_outside"] += outside > 0
                    else:
                        counts["minus_checks"] += 1
                        assert max(s - 2 * H, 0) ** 2 <= 2 * s, (m, r, u, sites, H)
                        counts["minus_positive_gap"] += s > 2 * H
    assert all(counts[k] for k in ("positive_outside", "minus_positive_gap"))
    print(dict(counts))


if __name__ == "__main__":
    native_case(8, 17, 3)
    native_case(8, 97, 8)
    rank_audit()
