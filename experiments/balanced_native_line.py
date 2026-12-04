"""Price radial phase menus and certify the mixed lines on degree-64 native inputs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt

from flint import fmpz_poly
from native_relative_mode_agreement import first_shell_audit

M, P, OMEGA = 32, 92801, 77597
GRID = 2**21
DEN = GRID + M
C = Fraction(206, 125)


def poly(terms):
    result = [0] * M
    for i, x in terms:
        quotient, j = divmod(i, M)
        result[j] += -x if quotient % 2 else x
    return tuple(result)


def multiply(a, b):
    return poly(
        (i + j, x * y) for i, x in enumerate(a) if x for j, y in enumerate(b) if y
    )


def conjugate(a):
    return poly((-i, x) for i, x in enumerate(a))


def shift(a, k):
    return poly((i + k, x) for i, x in enumerate(a))


def automorphism(a, j):
    return poly((i * j, x) for i, x in enumerate(a))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scaled(a, k):
    return tuple(k * x for x in a)


def round_contractively(a, denominator):
    # Write the rounded result over DEN. Truncation commutes with signed rotations.
    return tuple((1 if x >= 0 else -1) * (GRID * abs(x) // denominator) for x in a)


def radial(t, level=0):
    """Rounded phase of (1-Y^k)(1+Y^t)/(1+Y^k) with k=2^level."""
    k = 2**level
    assert k < M and M % k == 0
    numerator = multiply(poly(((0, 1), (k, -1))), poly(((0, 1), (t, 1))))
    # (1+Y^k) times the alternating series is exactly 2.
    reciprocal = poly((j * k, (-1) ** j) for j in range(M // k))
    seed = multiply(numerator, reciprocal)
    assert multiply(seed, poly(((0, 1), (k, 1)))) == scaled(numerator, 2)
    u = round_contractively(seed, sum(map(abs, seed)))
    for _ in range(24):
        cubic = multiply(multiply(u, conjugate(u)), u)
        u = round_contractively(
            add(scaled(u, 3 * DEN * DEN), scaled(cubic, -1)), 2 * DEN**3
        )
    return u


def norm(a):
    defining = fmpz_poly([1] + [0] * (M - 1) + [1])
    return abs(int(defining.resultant(fmpz_poly(list(a)))))


def cutoff(p):
    # Least integer z such that 4-(8/5)z/DEN <= c*(3/5)*p^(1/m).
    lo, hi = -2 * DEN, 2 * DEN
    while lo < hi:
        mid = (lo + hi) // 2
        if ((20 * DEN - 8 * mid) * C.denominator) ** M <= p * (
            3 * DEN * C.numerator
        ) ** M:
            hi = mid
        else:
            lo = mid + 1
    assert lo * lo > 2 * DEN * DEN
    return lo


def line_price(a, b, u, z):
    # h is 5*DEN times the field-valued Hermitian energy.
    cross = multiply(multiply(conjugate(a), u), b)
    assert cross[0] == z
    diag = add(multiply(a, conjugate(a)), multiply(b, conjugate(b)))
    h = add(scaled(diag, 5 * DEN), scaled(add(cross, conjugate(cross)), -4))
    cost = Fraction(h[0], 5 * DEN)
    # Both bins are signed binomials; all their prime factors are dyadic.
    content_norm = gcd(norm(a), norm(b))
    g_power = Fraction(norm(h), content_norm**2 * (5 * DEN) ** M)
    return cost, g_power, content_norm


def search(p=P, omega=OMEGA, level=0):
    cuts = cutoff(p)
    theta = omega * omega % p
    powers = [pow(theta, i, p) for i in range(2 * M)]
    rotations = {v: i for i, v in enumerate(powers)}
    assert len(rotations) == 2 * M
    counts = Counter()
    hits = []
    images = set()
    for t in range(1, M, 2):
        base = radial(t, level)
        for j in range(1, M, 2):
            u = automorphism(base, j)
            counts["radial directions"] += 1
            for l in range(1, M):
                b = poly(((0, 1), (l, 1)))
                wanted = -omega * (1 + powers[l]) % p
                assert wanted
                v = add(u, shift(u, l))
                counts["unrotated balls"] += 1
                for i, h in combinations(range(M), 2):
                    counts["digit pairs"] += 1
                    z = abs(v[i]) + abs(v[h])
                    if z < cuts:
                        continue
                    # A qualifying sum exceeds sqrt(2)*DEN. Both signs are forced.
                    left = 1 if v[i] > 0 else -1
                    right = 1 if v[h] > 0 else -1
                    residue = (left * powers[i] + right * powers[h]) % p
                    counts["threshold pairs"] += 1
                    if not residue:
                        continue
                    k = rotations.get(wanted * pow(residue, -1, p) % p)
                    if k is None:
                        continue
                    counts["native pairs"] += 1
                    a = shift(poly(((i, left), (h, right))), k)
                    rotated = shift(u, k)
                    cost, g_power, content_norm = line_price(a, b, rotated, z)
                    if (cost / C) ** M > g_power:
                        continue
                    counts["certified lines"] += 1
                    word = tuple(x for pair in zip(a, b) for x in pair)
                    assert sum(x * x for x in word) == 4
                    assert not sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p
                    hits.append((t, j, k, l, word, cost, g_power, content_norm))
                    images.add(word)
    print(
        "input",
        (p, omega),
        "level",
        level,
        "counts",
        dict(counts),
        "distinct words",
        len(images),
    )
    assert counts["radial directions"] == 256 and counts["unrotated balls"] == 7936
    assert counts["digit pairs"] == 3936256
    if not hits:
        return hits
    t, j, k, l, word, cost, g_power, content_norm = hits[0]
    print(
        "first(t,j,k,l)",
        (t, j, k, l),
        "signed sites",
        [(i, x) for i, x in enumerate(word) if x],
    )
    print(
        "Q",
        cost,
        "root lower",
        0.6 * p ** (1 / M),
        "actual line g",
        float(g_power) ** (1 / M),
        "content norm",
        content_norm,
        "first passing t",
        min(hit[0] for hit in hits),
    )
    return hits


def audit(p, omega, hits):
    checked, shell = first_shell_audit(2 * M, p, omega)
    assert checked == 341504
    images = {hit[4] for hit in hits}
    assert images <= set(shell)
    balanced = sum(sum(x * x for x in word[::2]) == 2 for word in shell)
    print(
        "prior shell excluded",
        checked,
        "actual original grade four",
        len(shell),
        "balanced",
        balanced,
    )
    return len(shell), balanced


def next_split_inputs(p, count):
    result = []
    while len(result) < count:
        p += 4 * M
        if any(p % q == 0 for q in range(2, isqrt(p) + 1)):
            continue
        nonresidue = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)
        g = pow(nonresidue, (p - 1) // (4 * M), p)
        omega = min(pow(g, j, p) for j in range(1, 4 * M, 2))
        assert pow(omega, 2 * M, p) == p - 1
        result.append((p, omega))
    return result


def main():
    hits = search()
    assert len(hits) == 4 and len({hit[4] for hit in hits}) == 2
    assert hits[0][:4] == (7, 29, 44, 11)
    assert audit(P, OMEGA, hits) == (128, 128)
    controls = next_split_inputs(P, 4)
    assert controls == [(94849, 287), (95233, 2498), (95617, 387), (95873, 4647)]
    expected_shells = [(384, 128), (384, 0), (128, 0), (0, 0)]
    for (p, omega), expected in zip(controls, expected_shells):
        original = search(p, omega, 0)
        assert not original
        assert audit(p, omega, original) == expected
    p, omega = controls[0]
    higher = search(p, omega, 1)
    assert len(higher) == 8 and len({hit[4] for hit in higher}) == 2
    assert higher[0][:4] == (5, 29, 15, 17) and higher[0][5] == Fraction(910359, 655370)
    assert audit(p, omega, higher) == expected_shells[0]


if __name__ == "__main__":
    main()
