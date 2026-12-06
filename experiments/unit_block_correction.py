"""Input-only search for native words whose odd block is a signed monomial.

Ranks the centered carriers using a determinant, then searches signed sparse
corrections by exact meet-in-the-middle in a finite additive group. Requires
python-flint. A native lower bound independently certifies the degree-64 run.
"""
import argparse
from bisect import bisect_left
from itertools import combinations, product
import json
from math import lcm

from flint import fmpz_mat

from half_degree_carrier_cut import check_input, norm, syndrome


def shift(v, j):
    m = len(v)
    return tuple(v[(i - j) % m] * (1 if i >= j else -1) for i in range(m))


def multiplication_matrix(a):
    return fmpz_mat(list(zip(*(shift(a, j) for j in range(len(a))))))


def conjugate(v):
    return (v[0],) + tuple(-x for x in reversed(v[1:]))


def centered_blocks(n, p, omega, g):
    h = tuple((g * pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
    return h[::2], h[1::2]


def rank_scales(n, p, omega, limit):
    divisor = p ** (n // 2 - 1)
    ranked = []
    for g in range(1, min(p - 1, limit) + 1):
        a, _ = centered_blocks(n, p, omega, g)
        index, remainder = divmod(abs(int(multiplication_matrix(a).det())), divisor)
        assert index > 0 and remainder == 0
        ranked.append((index, g))
    return sorted(ranked)


def quotient_data(a, b, p, index):
    """Return multiplication by a, common denominator D, and D*r, D*t."""
    matrix = multiplication_matrix(a)
    rhs = fmpz_mat([[-v, p * int(i == 0)] for i, v in enumerate(b)])
    fractions = matrix.solve(rhs)
    r = [fractions[i, 0] for i in range(len(a))]
    t = [fractions[i, 1] for i in range(len(a))]
    den = lcm(*(int(x.q) for x in r + t))
    assert index % den == 0
    return matrix, den, tuple(int(den * x) for x in r), tuple(int(den * x) for x in t)


def signed_records(columns, weight, den):
    m = len(columns)
    for sites in combinations(range(m), weight):
        for signs in product((-1, 1), repeat=weight):
            record = tuple(zip(sites, signs))
            key = tuple(sum(s * columns[j][i] for j, s in record) % den for i in range(m))
            yield record, key


def matching_corrections(target, multiplier, den, sites, counts):
    """Unique split after the first floor(weight/2) occupied coordinates."""
    m = len(multiplier)
    columns = [shift(multiplier, j) for j in range(m)]
    for weight in range(min(m, sites) + 1):
        left_weight = weight // 2
        dictionary = []
        for left, key in signed_records(columns, left_weight, den):
            last = left[-1][0] if left else -1
            dictionary.append((key, last, left))
            counts["left_records"] += 1
        dictionary.sort()
        for right, key in signed_records(columns, weight - left_weight, den):
            counts["right_records"] += 1
            complement = tuple((r - z) % den for r, z in zip(target, key))
            first = right[0][0] if right else m
            # Short tuple keys order just before records sharing their prefix.
            start = bisect_left(dictionary, (complement,))
            stop = bisect_left(dictionary, (complement, first))
            for i in range(start, stop):
                counts["matched_corrections"] += 1
                yield dictionary[i][2] + right


def recover(p, omega, a_matrix, b, den, r, t, correction):
    m = len(r)
    residual = list(r)
    z = [0] * m
    for j, sign in correction:
        z[j] = sign
        residual = [value - sign * delta for value, delta in zip(residual, shift(t, j))]
    assert all(value % den == 0 for value in residual)
    bar_x = tuple(value // den for value in residual)
    physical_product = (a_matrix * fmpz_mat([[v] for v in bar_x])).entries()
    assert all(v + u + p * w == 0 for v, u, w in zip(physical_product, b, z))
    word = tuple(y for i, x in enumerate(conjugate(bar_x)) for y in (x, int(i == 0)))
    assert syndrome(word, omega, p) == 0 and any(word)
    return word


def check_below_four(n, p, omega):
    powers = [pow(omega, i, p) for i in range(n)]
    residues = {sign * a % p: (i, sign)
                for i, a in enumerate(powers) for sign in (-1, 1)}
    # Distinctness rules out all words of squared norm one or two.
    assert len(residues) == 2 * n and 0 not in residues
    queries = 0
    for i, j in combinations(range(n), 2):
        for si, sj in product((-1, 1), repeat=2):
            queries += 1
            third = residues.get((-si * powers[i] - sj * powers[j]) % p)
            if third and j < third[0]:
                word = [0] * n
                word[i], word[j], word[third[0]] = si, sj, third[1]
                assert norm(word) == 3 and syndrome(word, omega, p) == 0
                return tuple(word), queries
    return None, queries


def search(n, p, omega, site_limit=3, scale_limit=None):
    check_input(n, p, omega)
    if scale_limit is None:
        scale_limit = 2 * n
    if site_limit < 0 or scale_limit <= 0:
        raise ValueError("the support limit must be nonnegative and the scale limit positive")
    triple, checks = check_below_four(n, p, omega)
    counts = {k: 0 for k in ("scales_ranked", "scales_searched", "left_records",
                              "right_records", "matched_corrections")}
    report = {"degree": n, "prime": p, "root": omega, "scale_limit": scale_limit,
              "site_limit": site_limit, "lower_bound_queries": checks, "counts": counts}
    if triple is not None:
        return dict(report, status="exact", lower_bound=3, upper=3, word=triple)
    best = None
    ranked = rank_scales(n, p, omega, scale_limit)
    counts["scales_ranked"] = len(ranked)
    for index, g in ranked:
        a, b = centered_blocks(n, p, omega, g)
        matrix, den, r, t = quotient_data(a, b, p, index)
        counts["scales_searched"] += 1
        for correction in matching_corrections(r, t, den, site_limit, counts):
            word = recover(p, omega, matrix, b, den, r, t, correction)
            energy = norm(word)
            if best is None or energy < best["upper"]:
                best = dict(upper=energy, word=word, scale=g, index=index,
                            common_denominator=den, odd_block_correction=correction)
            if energy == 4:
                return dict(report, status="exact", lower_bound=4, **best)
    return dict(report, status="upper_bound" if best else "inconclusive", lower_bound=4,
                **(best or {}))


def cross_check():
    cases = 0
    m = 4
    for den in (1, 2, 4, 7):
        for t, r in [((1, 2, -3, 4), (2, -1, 0, 3)), ((0, 0, 0, 0), (0, 0, 0, 0))]:
            columns = tuple(shift(t, i) for i in range(m))
            for cap in range(m + 1):
                counts = dict.fromkeys(("left_records", "right_records", "matched_corrections"), 0)
                found = list(matching_corrections(r, t, den, cap, counts))
                expected = set()
                for z in product((-1, 0, 1), repeat=m):
                    if sum(v != 0 for v in z) > cap:
                        continue
                    if all((sum(u * c[j] for u, c in zip(z, columns)) - r[j]) % den == 0
                           for j in range(m)):
                        expected.add(tuple((i, sign) for i, sign in enumerate(z) if sign))
                assert len(found) == len(expected) and set(found) == expected
                cases += 1
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", nargs="*", type=int, metavar="N_P_ROOT")
    parser.add_argument("--sites", type=int, default=3)
    parser.add_argument("--scales", type=int)
    args = parser.parse_args()
    if args.native and len(args.native) != 3:
        parser.error("supply n p omega, or no arguments for the native replay")
    n, p, omega = args.native or (64, 67073, 1266)
    result = search(n, p, omega, args.sites, args.scales)
    if not args.native:
        result["independent_join_checks"] = cross_check()
        if args.sites == 3 and args.scales is None:
            assert result["status"] == "exact" and result["upper"] == 4
            assert result["scale"] == 122 and result["index"] == 2308
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
