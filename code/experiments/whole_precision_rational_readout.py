"""Exercise p-adic attained moments, including a clustered missing key."""

from itertools import combinations
from math import comb

from flint import fmpz_mat


def valuation(v, p, cap):
    if not v:
        return cap
    d = 0
    while d < cap and v % p == 0:
        d += 1
        v //= p
    return d


def locator_check():
    p, h, modulus = 2, 4, 16
    count = 0
    saturated = 0
    for size in range(1, 5):
        for keys in combinations(range(modulus), size):
            for y in range(modulus):
                if y in keys:
                    continue
                distances = {a: valuation(y - a, p, h) for a in keys}
                weights = {}
                for v in sorted(keys, key=distances.get, reverse=True):
                    weights[v] = 1 + sum(
                        m for w, m in weights.items() if distances[w] > distances[v]
                    )
                threshold = 1 + sum(weights[v] * d for v, d in distances.items())
                for x in keys:
                    # Minimum valuation possible over every integer lift of x.
                    total = sum(weights[v] * valuation(x - v, p, h) for v in keys)
                    assert total >= threshold
                assert sum(weights.values()) < min(2**size, (1 + size) ** h)
                saturated += max(weights.values()) > 1
                count += 1
    example = (0, 2, 4, 5)
    assert sum(valuation(x - 8, 2, 6) for x in example) == 6
    assert sum(valuation(x - 21, 2, 6) for x in example) == 4
    print(
        f"Locator: {count} admitted-set/outsider pairs, {saturated} nonconstant weight assignments"
    )


def coordinates(row, basis):
    row = list(row)
    coeffs = []
    for j, pivot in enumerate(basis):
        q, rem = divmod(row[j], pivot[j])
        assert rem == 0
        coeffs.append(q)
        for t in range(j + 1, len(row)):
            row[t] -= q * pivot[t]
    return coeffs


def add_independent(row, pivots, p):
    row = [x % p for x in row]
    for j, x in enumerate(row):
        if not x:
            continue
        if j not in pivots:
            inv = pow(x, -1, p)
            pivots[j] = [a * inv % p for a in row]
            return True
        previous = pivots[j]
        for t in range(j, len(row)):
            row[t] = (row[t] - x * previous[t]) % p
    return False


def select_actual(candidates, degree, p, mod):
    dim = degree + 1
    identity = [[int(i == j) * mod for j in range(dim)] for i in range(dim)]
    rows = []
    for x in candidates:
        v = [1]
        for _ in range(degree):
            v.append(v[-1] * x % mod)
        rows.append(v)
    hermite = fmpz_mat(rows + identity).hnf().tolist()
    basis = [tuple(map(int, row)) for row in hermite if any(row)]
    assert len(basis) == dim
    pivots = {}
    for row in identity:
        add_independent(coordinates(row, basis), pivots, p)
    result = []
    for x, row in zip(candidates, rows):
        if add_independent(coordinates(row, basis), pivots, p):
            result.append(x)
    assert len(pivots) == dim
    return result


def cloud_check():
    p, h, cap, bits, degree_limit = 5, 3, 2, 21, 6
    modulus = p**h
    largest_degree = min(2**cap, (cap + 1) ** h) - 1
    mark_precision = 1 + (h - 1) * largest_degree
    mark_degree = degree_limit * (largest_degree + mark_precision)
    representatives = [0]
    max_candidates = 0
    for i in range(bits):
        candidates = sorted({x + step for x in representatives for step in (0, 2**i)})
        representatives = select_actual(candidates, mark_degree, p, p**mark_precision)
        max_candidates = max(max_candidates, len(candidates))
    assert len(representatives) <= comb(1 + mark_degree, 1)

    def readings(xs):
        seen = set()
        for x in xs:
            for b in (0, 1):
                z2 = -x + 25 * b
                den = (x * z2) ** 3
                if den % p:
                    seen.add((x**3 + z2**3) * pow(den, -1, modulus) % modulus)
        return seen

    actual = readings(range(modulus))
    acquired = readings(representatives)
    # On units x^(p-1)=1 mod p; a perturbation by 25 in z2 leaves two
    # possible reciprocal cube sums at 125. Nonunits are excluded poles.
    assert actual == acquired == {0, 50}
    assert len({x % modulus for x in representatives}) > cap
    assert len({x % modulus for x in range(2 ** min(bits, 8))}) == modulus
    print(
        f"Two branches, {2**bits} distinct x per branch; {len(representatives)} "
        f"univariate representatives per branch, peak {max_candidates} candidates. "
        f"Full reciprocal trace menu mod {modulus}: {sorted(acquired)}. "
        f"All {modulus} raw x residues occupied."
    )


if __name__ == "__main__":
    locator_check()
    cloud_check()
