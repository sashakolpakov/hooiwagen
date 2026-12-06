"""Join actual foreign records at small Gaussian slopes on four native inputs.

Run with python-flint. The two LLL source arms and five slopes are fixed before
pricing. The independent first-shell certification is only used for the audit.
"""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, product

from flint import fmpz, fmpz_mat

CASES = (
    (64, 67073, 1266, 4),
    (16, 99713, 43978, 8),
    (128, 6394600193, 2277866849, 5),
    (128, 5233184513, 3567123032, 7),
)
SCALES = ((1, 0), (1, 1), (2, 0), (2, 1), (1, 2))


def energy(word):
    return sum(c * c for _, c in word)


def evaluation(word, powers, p):
    return sum(c * powers[j] for j, c in word) % p


def gcd_gaussian(a, b):
    while b != (0, 0):
        ar, ai = a
        br, bi = b
        norm = br * br + bi * bi
        re = (ar * br + ai * bi + norm // 2) // norm
        im = (ai * br - ar * bi + norm // 2) // norm
        a, b = b, (ar - br * re + bi * im, ai - br * im - bi * re)
    return a


def primitive(word, n):
    coefficients = dict(word)
    h = n // 2
    lanes = sorted({j % h for j in coefficients})
    g = (0, 0)
    for j in lanes:
        g = gcd_gaussian(g, (coefficients.get(j, 0), coefficients.get(j + h, 0)))
        if g in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            return word, True
    if g == (0, 0):
        return (), False
    re, im = g
    norm = re * re + im * im
    result = {}
    for j in lanes:
        a, b = coefficients.get(j, 0), coefficients.get(j + h, 0)
        first, second = a * re + b * im, b * re - a * im
        assert first % norm == second % norm == 0
        if first:
            result[j] = first // norm
        if second:
            result[j + h] = second // norm
    return tuple(sorted(result.items())), False


def linear_combination(x, y, scale, shift, n):
    result = defaultdict(int)
    for word, move, weight in ((x, 0, scale[0]), (x, n // 2, scale[1]), (y, shift, 1)):
        if weight:
            for j, value in word:
                wraps, site = divmod(j + move, n)
                result[site] += (-weight if wraps % 2 else weight) * value
    return tuple(sorted((j, c) for j, c in result.items() if c))


def native_rows(n, p, powers):
    matrix = fmpz_mat(n, n)
    matrix[0, 0] = p
    for j in range(1, n):
        matrix[j, 0] = -powers[j]
        matrix[j, j] = 1
    rows = []
    for row in matrix.lll(delta=0.75).tolist():
        word = tuple((j, int(c)) for j, c in enumerate(row) if c)
        assert evaluation(word, powers, p) == 0
        rows.append(word)
    return rows


def source(rows, omit_cheapest, minimum_row, n, p, powers):
    records = {}
    generated = 0
    for owner, row in enumerate(rows):
        if len(row) > 14 or (omit_cheapest and energy(row) == minimum_row):
            continue
        for k in range(1, min(6, len(row))):
            for word in combinations(row, k):
                generated += 1
                if word in records:
                    continue
                residue = evaluation(word, powers, p)
                if residue and primitive(word, n)[1]:
                    records[word] = (owner, residue)
    return records, generated


@dataclass(frozen=True)
class Hit:
    shift: int
    cost_x: int
    cost_y: int
    ratio: int
    word: tuple


def price(records, n, p, powers, cap):
    root_log = {pow(powers[1], j, p): j for j in range(2 * n)}
    assert len(root_log) == 2 * n
    buckets = defaultdict(list)
    for y, (owner, ey) in records.items():
        buckets[pow(ey, 2 * n, p)].append((y, owner, pow(ey, -1, p)))
    result = {}
    for scale in SCALES:
        coefficient = (scale[0] + scale[1] * powers[n // 2]) % p
        count = 0
        histogram = defaultdict(int)
        owners = {}
        for x, (left, ex) in records.items():
            key = pow(coefficient * ex % p, 2 * n, p)
            for y, right, inverse in buckets.get(key, ()):
                if left == right:
                    continue
                t = root_log[-coefficient * ex * inverse % p]
                count += 1
                combined = linear_combination(x, y, scale, t, n)
                word, _ = primitive(combined, n)
                cost = energy(word)
                if not 0 < cost <= cap:
                    continue
                assert evaluation(word, powers, p) == 0
                histogram[cost] += 1
                owners.setdefault(
                    (cost, left, right),
                    Hit(t, energy(x), energy(y), ex * inverse % p, word),
                )
        result[scale] = count, dict(histogram), owners
    return result


def certify_positive_lower_bound(n, p, root, grade):
    """Meet the two remaining signed subsets after pinning a positive digit."""
    powers = [pow(root, j, p) for j in range(n)]
    probes = 0
    for pivot in (1, 2):
        remaining = grade - 1 - pivot * pivot
        if remaining < 0:
            continue
        # Through seven there cannot be two doubles. If a double exists,
        # sign and rotate that one to the pivot. Otherwise pin a unit.
        assert grade <= 8
        sites = range(1, n)
        cache = {}
        for size in range(remaining + 1):
            small = size // 2
            large = size - small
            if small not in cache:
                index = defaultdict(list)
                for coords in combinations(sites, small):
                    mask = sum(1 << j for j in coords)
                    for signs in product((-1, 1), repeat=small):
                        residue = sum(s * powers[j] for j, s in zip(coords, signs)) % p
                        index[residue].append(mask)
                cache[small] = index
            for coords in combinations(sites, large):
                mask = sum(1 << j for j in coords)
                for signs in product((-1, 1), repeat=large):
                    residue = (
                        -pivot - sum(s * powers[j] for j, s in zip(coords, signs))
                    ) % p
                    probes += 1
                    assert all(mask & other for other in cache[small].get(residue, ()))
    return probes


def main():
    for n, p, root, audit_grade in CASES:
        assert fmpz(p).is_prime() and pow(root, n, p) == p - 1
        powers = [pow(root, j, p) for j in range(n)]
        rows = native_rows(n, p, powers)
        cap = min(map(energy, rows))
        assert p > 12 * max(map(energy, rows))  # Bounds q(Ax+shift(y)) on this menu.
        print(f"n={n}, p={p}, LLL cap={cap}", flush=True)
        chosen = None
        for omit_cheapest in (False, True):
            records, generated = source(rows, omit_cheapest, cap, n, p, powers)
            results = price(records, n, p, powers, cap)
            live = [q for _, hist, _ in results.values() for q in hist]
            print(
                f"  omit cheapest={omit_cheapest}: {generated} generated, "
                f"{len(records)} primitive foreign records, "
                f"{sum(s[0] for s in results.values())} physical pairs, "
                f"best={min(live, default=None)}.",
                flush=True,
            )
            # Display these specific arms as comparisons with the older fixtures.
            if omit_cheapest == (n == 16 or p == 6394600193):
                chosen = results
        audit = certify_positive_lower_bound(n, p, root, audit_grade)
        assert any(hist.get(audit_grade) for _, hist, _ in chosen.values())
        if n == 128:
            assert all(not chosen[scale][1].get(audit_grade) for scale in SCALES[1:])
        direct_count, direct_hist, direct_owners = chosen[1, 0]
        mixed_count, mixed_hist, mixed_owners = chosen[1, 1]
        direct = {(a, b) for grade, a, b in direct_owners if grade == audit_grade}
        mixed = {(a, b) for grade, a, b in mixed_owners if grade == audit_grade}
        fresh = sorted(
            (a, b) for a, b in mixed if (a, b) not in direct and (b, a) not in direct
        )
        assert len(fresh) == {16: 13, 64: 14, 128: 0}[n]
        print(
            f"  lower-shell audit={audit} signed probes; mu={audit_grade}. "
            f"Unit slope {direct_hist.get(audit_grade, 0)}/{direct_count} "
            f"({len(direct)} owners); 1+i {mixed_hist.get(audit_grade, 0)}/{mixed_count} "
            f"({len(mixed)} owners, {len(fresh)} new even up to reversal).",
            flush=True,
        )
        if fresh:
            a, b = fresh[0]
            hit = mixed_owners[audit_grade, a, b]
            assert pow(hit.ratio, 2 * n, p) != 1
            print(f"  owners {(a, b)}: {hit}", flush=True)


if __name__ == "__main__":
    main()
