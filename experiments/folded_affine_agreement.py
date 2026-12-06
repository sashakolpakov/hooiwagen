"""Blind folded-polynomial agreement over Z/31^3 with incomplete affine predictions."""

from itertools import product
from math import prod
from random import Random

P, T = 31, 3
MOD = P**T
GAMMA, S, DEGREE = 3, 3, 4


def valuation(x):
    x %= MOD
    if not x:
        return T
    v = 0
    while not x % P:
        x //= P
        v += 1
    return v


def solve(matrix, rhs):
    """Particular solution and independent cyclic kernel generators via Smith elimination."""
    m, n = len(matrix), len(matrix[0])
    a = [[v % MOD for v in row] for row in matrix]
    b = [v % MOD for v in rhs]
    transform = [[int(i == j) for j in range(n)] for i in range(n)]
    scales = []
    k = 0
    while k < min(m, n):
        best, i, j = T, k, k
        for ri in range(k, m):
            for cj in range(k, n):
                v = valuation(a[ri][cj])
                if v < best:
                    best, i, j = v, ri, cj
                if best == 0:
                    break
            if best == 0:
                break
        if best == T:
            break
        a[k], a[i] = a[i], a[k]
        b[k], b[i] = b[i], b[k]
        for row in a + transform:
            row[j], row[k] = row[k], row[j]
        g = P**best
        inv = pow(a[k][k] // g, -1, MOD)
        a[k] = [v * inv % MOD for v in a[k]]
        b[k] = b[k] * inv % MOD
        for ri in range(k + 1, m):
            mult = a[ri][k] // g
            if mult:
                a[ri] = [(x - mult * y) % MOD for x, y in zip(a[ri], a[k], strict=True)]
                b[ri] = (b[ri] - mult * b[k]) % MOD
        for cj in range(k + 1, n):
            mult = a[k][cj] // g
            if mult:
                # The pivot column is zero outside the pivot, already reduced.
                a[k][cj] = 0
                for row in transform:
                    row[cj] = (row[cj] - mult * row[k]) % MOD
        scales.append(g)
        k += 1
    if any(b[i] % g for i, g in enumerate(scales)) or any(b[k:]):
        return None
    coordinates = [b[i] // g for i, g in enumerate(scales)] + [0] * (n - k)
    particular = tuple(
        sum(x * y for x, y in zip(row, coordinates, strict=True)) % MOD
        for row in transform
    )
    generators = [
        (tuple(row[i] * (MOD // g) % MOD for row in transform), g)
        for i, g in enumerate(scales + [MOD] * (n - k))
        if g > 1
    ]
    return particular, generators


def evaluate(coeff, x):
    acc = 0
    for v in reversed(coeff):
        acc = (x * acc + v) % MOD
    return acc


def folded(coeff, x):
    return tuple(evaluate(coeff, x * GAMMA**j) for j in range(S))


def make_example():
    rng = Random(85290)
    secret = tuple(rng.randrange(MOD) for _ in range(DEGREE + 1))
    assert len({pow(GAMMA, j, P) for j in range(P - 1)}) == P - 1
    pole = GAMMA**2
    sites, types = [], []
    for x in range(1, P):
        slope = 5 + 2 * x
        normal = ((pole * slope + P) % MOD, (-pole - slope) % MOD, 1)
        if any(v % P == 0 for v in normal):
            continue
        i = len(sites)
        true = folded(secret, x)
        error = {3: 1, 9: P, 16: P**2}.get(i, 0)
        rhs = (sum(z * u for z, u in zip(normal, true, strict=True)) + error) % MOD
        inv = pow(normal[0], -1, MOD)
        generators = [((-normal[1] * inv) % MOD, 1, 0), ((-inv) % MOD, 0, 1)]
        offset = (rhs * inv % MOD, 0, 0)
        kind = "hyperplane"
        if i == 1:
            # This affine submodule has only one torsion generator of order 31.
            g = tuple((P**2 * GAMMA ** (2 * j)) % MOD for j in range(S))
            offset = tuple((z - 7 * u) % MOD for z, u in zip(true, g, strict=True))
            generators = [g]
            kind = "torsion line"
        elif i == 5:
            # Full rank in its hyperplane over the fraction field, non-saturated modulo P^3.
            offset = tuple(
                (z - 4 * u) % MOD for z, u in zip(true, generators[0], strict=True)
            )
            generators[1] = tuple(P * u % MOD for u in generators[1])
            kind = "non-saturated"
        sites.append((x, offset, generators))
        types.append((kind, error))
    return sites, types, secret


def interpolation(sites, H):
    width = H - DEGREE
    matrix = []
    for x, offset, gs in sites:
        powers = [pow(x, j, MOD) for j in range(H)]
        for include, y in [(True, offset)] + [(False, g) for g in gs]:
            row = powers[:] if include else [0] * H
            for v in y:
                row.extend(v * z % MOD for z in powers[:width])
            matrix.append(row)
    n = H + S * width
    assert len(matrix) < n
    _, generators = solve(matrix, [0] * len(matrix))
    relations = [g for g, order in generators if order == MOD]
    assert all(
        any(v % P for v in g)
        and all(
            sum(a * b for a, b in zip(row, g, strict=True)) % MOD == 0 for row in matrix
        )
        for g in relations
    )
    return relations, len(matrix), n


def recurrence(q, H):
    w = H - DEGREE
    blocks = [q[H + i * w : H + (i + 1) * w] for i in range(S)]
    return [
        [
            sum(block[degree - k] * GAMMA ** (i * k) for i, block in enumerate(blocks))
            % MOD
            if 0 <= degree - k < w
            else 0
            for k in range(DEGREE + 1)
        ]
        for degree in range(H)
    ], [(-v) % MOD for v in q[:H]]


def member(x, site):
    _, offset, gs = site
    result = solve(
        list(zip(*gs, strict=True)),
        [(a - b) % MOD for a, b in zip(x, offset, strict=True)],
    )
    return result is not None


def acquire(sites, H):
    relations, m, n = interpolation(sites, H)
    # Pick by measured kernel order, independently of the unknown target.
    best = None
    for q in relations:
        a, b = recurrence(q, H)
        solved = solve(a, b)
        if solved is None:
            return [], None
        x0, gs = solved
        size = prod(order for _, order in gs)
        if best is None or size < best[0]:
            best = size, x0, gs, q
    size, x0, gs, q = best
    assert size <= MOD ** (S - 1)
    words = []
    for digits in product(*(range(order) for _, order in gs)):
        f = tuple(
            (z + sum(c * g[i] for c, (g, _) in zip(digits, gs, strict=True))) % MOD
            for i, z in enumerate(x0)
        )
        agreement = tuple(member(folded(f, s[0]), s) for s in sites)
        if sum(agreement) >= H:
            words.append((f, agreement))
    return words, (m, n, len(relations), size)


def main():
    sites, types, secret = make_example()
    H = len(sites) - 3
    words, log = acquire(sites, H)
    m, n, count, size = log
    expected = {
        tuple((v + (a * P**2 if i == 2 else 0)) % MOD for i, v in enumerate(secret))
        for a in range(P)
    }
    assert {f for f, _ in words} == expected
    assert all(bits == tuple(error == 0 for _, error in types) for _, bits in words)
    for site, (kind, _) in zip(sites, types, strict=True):
        if kind != "hyperplane":
            continue
        _, _, (a, b) = site
        assert all((a[i] * b[j] - a[j] * b[i]) % P for i in range(S) for j in range(i))
    for f, agreement in words:
        for site, (kind, _), expected_member in zip(
            sites, types, agreement, strict=True
        ):
            x, offset, gs = site
            delta = tuple(
                (v - z) % MOD for v, z in zip(folded(f, x), offset, strict=True)
            )
            if kind == "torsion line":
                direct = any(
                    all(
                        (v - k * g) % MOD == 0
                        for v, g in zip(delta, gs[0], strict=True)
                    )
                    for k in range(P)
                )
            else:
                a, b = gs
                stride = b[2]
                direct = (
                    delta[2] % stride == 0
                    and (delta[0] - delta[1] * a[0] - (delta[2] // stride) * b[0]) % MOD
                    == 0
                )
            assert direct == expected_member
    print(
        f"Z/{MOD}, {len(sites)} bases, {sum(k == 'hyperplane' for k, _ in types)} "
        f"hyperplanes with every pair projection full, three corrupted offsets, threshold {H}"
    )
    print(
        f"interpolation {m} by {n}, {count} primitive basis relations; "
        f"smallest measured kernel {size}, {len(words)} verified outputs"
    )


if __name__ == "__main__":
    main()
