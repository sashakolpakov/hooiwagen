"""Three translated projective probes, a certified affine skew equation, and exact CVP."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt, lcm

from flint import fmpz, fmpz_mat


def evaluate(word, root, p):
    total = 0
    for value in reversed(word):
        fraction = Fraction(value)
        total = (
            total * root + fraction.numerator * pow(fraction.denominator, -1, p)
        ) % p
    return total


def remove_p_fraction(value, p):
    """Take away the centered fraction of p-power denominator."""
    value = Fraction(value)
    primary, rest = 1, value.denominator
    while rest % p == 0:
        primary *= p
        rest //= p
    if primary == 1:
        return value
    top = value.numerator * pow(rest, -1, primary) % primary
    if 2 * top > primary:
        top -= primary
    result = value - Fraction(top, primary)
    assert result.denominator % p and abs(result - value) <= Fraction(1, 2)
    return result


def stable_base(target, cost_cap, residue, p):
    """Preserve the exact rational winner while prescribing all finite residues."""
    n = len(target)
    radius = isqrt(cost_cap) + int(isqrt(cost_cap) ** 2 != cost_cap) + 3
    digits = [(4 * radius + 5) ** j for j in range(n)]
    height = sum(u * u for u in digits)
    length = isqrt(height) + int(isqrt(height) ** 2 != height)
    denom = lcm(*(Fraction(v).denominator for v in target))
    eta = Fraction(1, 64 * denom * radius * length)
    H = 1 + p * (16 * radius * (n + 2) * eta.denominator)
    interior = [Fraction(t) + eta * v for t, v in zip(target, digits)]
    base = [
        Fraction(a + p * round((H * mid - a) / p), H)
        for a, mid in zip(residue, interior)
    ]
    assert sum((a - b) ** 2 for a, b in zip(base, interior)) <= Fraction(
        n * p * p, 4 * H * H
    )
    assert Fraction(n * p + 2, H) < eta / (8 * radius)
    return base, H


def normal_lattice(n, p, normals):
    """Rows are triples of integral polynomials proportional to each prescribed normal."""
    size = 3 * n
    equations = []
    for root, normal in normals:
        pivot = next(j for j, value in enumerate(normal) if value % p)
        powers = [pow(root, i, p) for i in range(n)]
        for block in range(3):
            if block != pivot:
                row = [0] * size
                row[n * block : n * (block + 1)] = [
                    normal[pivot] * h % p for h in powers
                ]
                row[n * pivot : n * (pivot + 1)] = [
                    -normal[block] * h % p for h in powers
                ]
                equations.append(row)
    pivots = []
    for col in range(size):
        level = len(pivots)
        index = next(
            (j for j in range(level, len(equations)) if equations[j][col] % p), None
        )
        if index is None:
            continue
        equations[level], equations[index] = equations[index], equations[level]
        factor = pow(equations[level][col], -1, p)
        equations[level] = [v * factor % p for v in equations[level]]
        for j, row in enumerate(equations):
            if j != level and row[col]:
                equations[j] = [
                    (v - row[col] * w) % p for v, w in zip(row, equations[level])
                ]
        pivots.append(col)
    assert len(pivots) == 2 * len(normals)
    basis = []
    for col in range(size):
        row = [0] * size
        row[col] = p if col in pivots else 1
        if col not in pivots:
            for pivot, eq in zip(pivots, equations):
                row[pivot] = -eq[col] % p
        basis.append(row)
    return fmpz_mat(basis)


def lift_absolute(flat, g, target, cost_cap, bound, p, omega):
    """Enumerate only free physical digits of one certified affine skew equation."""
    n = len(g)
    c0, c1, c2 = (flat[k * n : (k + 1) * n] for k in range(3))
    rows = [[0] * n + [-c0[i]] for i in range(n)]
    for col in range(n):
        for arr, exponent in ((c1, 1), (c2, 5)):
            for j, value in enumerate(arr):
                power = (exponent * col + j) % (2 * n)
                rows[power % n][col] += value if power < n else -value
    echelon, denominator, rank = fmpz_mat(rows).rref()
    basis = [list(map(int, r)) for r in echelon.tolist()[:rank]]
    denominator = int(denominator)
    pivots = [next(i for i, v in enumerate(row) if v) for row in basis]
    if n in pivots:
        return set(), 0
    free = [i for i in range(n) if i not in pivots]
    assert len(free) <= 2
    outputs = set()
    for digits in product(range(-isqrt(bound), isqrt(bound) + 1), repeat=len(free)):
        z = [0] * n
        for index, value in zip(free, digits):
            z[index] = value
        for pivot, row in zip(pivots, basis):
            num = row[-1] - sum(row[i] * z[i] for i in free)
            if num % denominator:
                break
            z[pivot] = num // denominator
        else:
            x = tuple(a + b for a, b in zip(g, z))
            if (
                sum(v * v for v in z) <= bound
                and evaluate(x, omega, p) == 0
                and sum((xi - ti) ** 2 for xi, ti in zip(x, target)) <= cost_cap
            ):
                outputs.add(x)
    return outputs, len(free)


def markers(table, delta, p):
    """Reconstruct the asymptote of each observed triple locally."""
    classes = defaultdict(dict)
    for root, values in table.items():
        h0, h1, h2 = values
        if len(set(values)) != 3:
            continue
        c = (h2 + h0 - 2 * h1) * pow(2 * (h1 - h2) % p, -1, p) % p
        marker = ((h1 * (1 + c) - h0) * pow(c, -1, p) % p) if c else None
        F = (
            list(values)
            if marker is None
            else [pow((u - marker) % p, -1, p) for u in values]
        )
        assert (F[0] - 2 * F[1] + F[2]) % p == 0
        length = pow((F[0] - F[1]) % p, -1, p)
        classes[marker][root] = ((evaluate(delta, root, p) + length * F[0]) % p, length)
    return classes


def run():
    n, omega, cap = 16, 44, 4
    p = omega**n + 1
    assert fmpz(p).is_prime()
    denominator = (1 << 321) + 1
    assert denominator % p
    target = [Fraction(0)] * n
    target[0] = omega + Fraction(4, 7)
    target[1] = -2
    target[2] = Fraction(3, 5)
    target[3] = Fraction(p, denominator)
    target[4] = Fraction(1, p**4)
    probe_center = [remove_p_fraction(v, p) for v in target]
    g = list(map(round, target))
    desired = [evaluate([v], 0, p) for v in probe_center]
    stable, H = stable_base(target, cap, desired, p)
    assert H % p == 1
    assert all(
        evaluate(stable, r, p) == evaluate(probe_center, r, p) for r in range(1, n + 1)
    )
    delta = [a - b for a, b in zip(probe_center, g)]
    bound = (isqrt(cap) + isqrt(n) // 2) ** 2
    threshold = next(
        k for k in range(1, n + 1) if p ** (2 * k) > (1 + 2 * bound) ** (3 * n)
    )
    supplier = [omega, 1] + [0] * (n - 2)
    assert evaluate(supplier, omega, p) != 0
    roots = [pow(omega, j, p) for j in range(1, 2 * n, 2)]
    table = {}
    for j, root in zip(range(1, 2 * n, 2), roots):
        ua = (evaluate(supplier, root, p) - evaluate(stable, root, p)) % p
        ub = (evaluate(supplier, -root, p) - evaluate(stable, -root, p)) % p
        a, b, c, d = (17, 23, 7, 13) if j % 4 == 1 else (251, 83, 71, 109)
        assert (a * d - b * c) % p
        table[root] = tuple(
            (a * (ua - s) + b * (ub - s))
            * pow((c * (ua - s) + d * (ub - s)) % p, -1, p)
            % p
            for s in (0, 1, 2)
        )
    del table[roots[2]]
    table[roots[3]] = (
        table[roots[3]][0],
        table[roots[3]][1],
        (table[roots[3]][2] + 1) % p,
    )
    classes = markers(table, delta, p)
    hits = set()
    stats = []
    for cloud in classes.values():
        normals = []
        for u, (cu, lu) in cloud.items():
            other = pow(u, 5, p)
            if other in cloud:
                cv, lv = cloud[other]
                normals.append((u, ((lu * cv - lv * cu) % p, lv, -lu % p)))
        if len(normals) < threshold:
            continue
        reduced = normal_lattice(n, p, normals).lll(delta=0.99, eta=0.51, gram="exact")
        for row in reduced.tolist():
            row = list(map(int, row))
            if not any(row[n:]):
                continue
            if ((1 + 2 * bound) * sum(a * a for a in row)) ** n >= p ** (
                2 * len(normals)
            ):
                continue
            for u, normal in normals:
                vals = [evaluate(row[n * j : n * (j + 1)], u, p) for j in range(3)]
                assert all(
                    (vals[i] * normal[j] - vals[j] * normal[i]) % p == 0
                    for i in range(3)
                    for j in range(i)
                )
            words, dimension = lift_absolute(row, g, target, cap, bound, p, omega)
            stats.append((len(normals), dimension, len(words)))
            hits.update(words)
            break
    expected = (omega, -1) + tuple([0] * (n - 2))
    assert hits == {expected}
    # Every nonzero P=(omega-X)R vector has length at least omega-1.
    # The verified distance is < 2, so this closest point is unique.
    assert (omega - 1) ** 2 > 4 * cap
    value = sum((a - b) ** 2 for a, b in zip(expected, target))
    assert value < cap
    print(
        "n, p, target denominator bit height, cap, integral residual bound",
        n,
        p,
        max(Fraction(x).denominator.bit_length() for x in target),
        cap,
        bound,
    )
    print(
        "local markers, threshold, (starts, physical dimension, verified count)",
        len(classes),
        threshold,
        stats,
    )
    print("nearest physical word", expected)
    print("exact squared distance = 1+(4/7)^2+(3/5)^2+(p/(2^321+1))^2+1/p^8")
    assert value == 1 + Fraction(4, 7) ** 2 + Fraction(3, 5) ** 2 + Fraction(
        p, denominator
    ) ** 2 + Fraction(1, p**8)


def tie_replay():
    n, p, omega = 8, 17, 3
    f = (1, 1, 0, 0, 1, 0, 0, 0)
    target = [Fraction(v, 2) for v in f]
    corners = [
        (bits[0], bits[1], 0, 0, bits[2], 0, 0, 0) for bits in product((0, 1), repeat=3)
    ]
    native = [x for x in corners if not evaluate(x, omega, p)]
    assert set(native) == {tuple([0] * n), f}
    # Every other ambient grid point has squared distance at least 7/4.
    # The eight corners have squared distance 3/4 before the perturbation.
    for coordinate in (None, 0, 1):
        tag = [0] * n
        if coordinate is not None:
            tag[coordinate] = 1
        center, _ = stable_base(target, 1, tag, p)
        assert all(
            evaluate(center, r, p) == evaluate(tag, r, p) for r in range(1, n + 1)
        )
        assert (
            min(native, key=lambda x: sum((a - b) ** 2 for a, b in zip(x, center))) == f
        )
    print(
        "tied native minima at original target, rewired probes, unique common winner",
        len(native),
        3,
        f,
    )


if __name__ == "__main__":
    run()
    tie_replay()
