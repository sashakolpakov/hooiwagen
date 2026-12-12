"""Replay signed polarization entirely inside two exact graded residue cells."""

from collections import Counter
from itertools import combinations, product
from math import factorial, gcd, isqrt

from flint import fmpz_mat
from integral_score_join import hnf
from relative_target_forms import multiply, powers


def four_squares(value):
    for a in range(isqrt(value) + 1):
        for b in range(isqrt(value - a * a) + 1):
            for c in range(isqrt(value - a * a - b * b) + 1):
                r = value - a * a - b * b - c * c
                d = isqrt(r)
                if d * d == r:
                    return a, b, c, d
    raise AssertionError("nonnegative four-square remainder expected")


def signed_atoms(v):
    """A zero-mass odd integer measure on signs with first moment 4v."""
    all_plus = (1,) * len(v)
    ans = Counter()
    for i, value in enumerate(v):
        flipped = tuple(-1 if j == i else 1 for j in range(len(v)))
        for pt, scalar in ((all_plus, 1), (flipped, -1)):
            ans[pt] += scalar * value
            ans[tuple(-s for s in pt)] -= scalar * value
    return {s: a for s, a in ans.items() if a}


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def local_index(position, scores, n):
    m = n // 2
    common = gcd(*scores)
    g = [v // common for v in scores]
    delta = g[0] * g[3] - g[1] * g[2]
    assert delta
    h, t = fmpz_mat([[a] for a in g]).hnf(transform=True)
    kernel = [c for c, r in zip(t.tolist(), h.tolist()) if not any(r)]
    rotations = []
    for vector in kernel:
        physical = [0] * n
        for i, v in zip(position, vector):
            physical[i] = int(v)
        a, b = tuple(physical[::2]), tuple(physical[1::2])
        for _ in range(m):
            rotations.append(a + b)
            a, b = (-a[-1],) + a[:-1], (-b[-1],) + b[:-1]
    basis = hnf(rotations)
    assert len(basis) == 2 * m
    index = abs(int(fmpz_mat(basis).det()))
    assert abs(delta) % index == 0
    return index, delta


def coordinate_products(values, m):
    acc = (1,) + (0,) * (m - 1)
    for v in values:
        acc = multiply(acc, v)
    return acc


def replay():
    n, p, degree, k = 32, 193, 2, 2
    omega = next(r for r in range(2, p) if pow(r, n, p) == p - 1)
    h = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
    # Nonzero left-class anchor and nonzero raw carrier.
    base = [0] * n
    base[0] = 1
    target = p
    E, F = 45, 28
    used = {0}
    cases = []
    directions = []
    indices = []
    for _ in range(degree):
        pos = next(
            (i, i + 2, j, j + 2)
            for i in range(0, n - 2, 2)
            for j in range(1, n - 2, 2)
            if not ({i, i + 2, j, j + 2} & used) and h[i] * h[j + 2] != h[i + 2] * h[j]
        )
        used.update(pos)
        g = tuple(h[i] for i in pos)
        index, delta = local_index(pos, g, n)
        indices.append(index)
        # The shift-pair syzygies use both coordinate axes of the lower field.
        v = (g[1], -g[0], g[3], -g[2])
        assert sum(a * b for a, b in zip(g, v)) == 0
        atoms = signed_atoms(v)
        assert sum(atoms.values()) == 0
        for i in range(4):
            assert sum(a * s[i] for s, a in atoms.items()) == 4 * v[i]
            for j in range(4):
                assert sum(a * s[i] * s[j] for s, a in atoms.items()) == 0
        cases.append((pos, atoms))
        full = [0] * n
        for i, value in zip(pos, v):
            full[i] = value
        directions.append((tuple(full[::2]), tuple(full[1::2])))
        print("group", pos, "normalized determinant", delta, "exact quotient index", index)

    background = []
    base_score = sum(x * y for x, y in zip(base, h))
    for sign in (-1, 1):
        start = base.copy()
        start[0] += sign * k * k
        weight = k * k + sign * (target - base_score)
        fills = [0] * n
        for parity, budget in ((0, E), (1, F)):
            remaining = budget - 2 * degree * k * k - sum(x * x for x in start[parity::2])
            assert remaining >= 0 and remaining % (k * k) == 0
            sites = [i for i in range(parity, n, 2) if i not in used][:4]
            for i, q in zip(sites, four_squares(remaining // (k * k))):
                fills[i] = k * q
        for orientation in (-1, 1):
            background.append((tuple(x + orientation * y for x, y in zip(start, fills)), weight))
    C0 = 4 * k * k
    assert sum(weight for _, weight in background) == C0
    assert sum(w * sum(i * j for i, j in zip(x, h)) for x, w in background) == C0 * target

    m = n // 2
    res = {(i, j): [0] * m for i in range(degree + 1) for j in range(degree + 1 - i)}
    payload = [[0] * m for _ in range(degree + 1)]
    count = 0
    for choices in product(*(list(atoms.items()) for _, atoms in cases)):
        for origin, background_weight in background:
            x = list(origin)
            weight = background_weight
            for (signs, coeff), (pos, _) in zip(choices, cases):
                weight *= coeff
                for site, signed_digit in zip(pos, signs):
                    x[site] += k * signed_digit
            a, b = tuple(x[::2]), tuple(x[1::2])
            assert sum(y * y for y in a) == E and sum(y * y for y in b) == F
            s = sum(y * c for y, c in zip(a, h[::2]))
            z = sum(y * c for y, c in zip(b, h[1::2]))
            assert s % k == 1 and z % k == 0
            count += 1
            ap, bp = powers(a, degree), powers(b, degree)
            for (i, j), row in res.items():
                term = multiply(ap[i], bp[j])
                for t, c in enumerate(term):
                    row[t] += weight * (s + z - target) * c
                    if i + j == degree:
                        payload[i][t] += weight * c
    assert all(not any(row) for row in res.values())
    assert any(any(row) for row in payload)
    for j in range(degree + 1):
        polarized = (0,) * m
        for left in combinations(range(degree), j):
            chosen = [directions[i][0 if i in left else 1] for i in range(degree)]
            polarized = plus(polarized, coordinate_products(chosen, m))
        factor = C0 * (4 * k) ** degree * factorial(j) * factorial(degree - j)
        assert tuple(payload[j]) == tuple(factor * v for v in polarized)
    print(
        "n, p, root",
        n,
        p,
        omega,
        "raw target",
        target,
        "grades",
        E,
        F,
        "classes mod 2",
        (1, 0),
        "group indices",
        indices,
    )
    print(
        count, "signed input records, all residual entries zero, all polarized coordinates matched"
    )


if __name__ == "__main__":
    replay()
