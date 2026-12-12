"""Find conductor lines in S(v,w) intersected with X S(v,w). Requires python-flint."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt

from flint import fmpq_poly, fmpz_mat
from isometric_intersection_fold import line_basis, native_basis, shortest
from rational_control_line_cuts import basis, energy, evaluate

U = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
ZERO = fmpq_poly()


def split(poly):
    """Return a,b with poly(U) = a(U^2) + U b(U^2)."""
    return tuple(fmpq_poly([poly[i] for i in range(j, len(poly), 2)]) for j in (0, 1))


def interlace(a, b=ZERO):
    return fmpq_poly(
        [(a if i % 2 == 0 else b)[i // 2] for i in range(2 * max(len(a), len(b)))]
    )


def reciprocal(poly, modulus):
    common, coefficient, _ = poly.xgcd(modulus)
    assert common == 1
    return coefficient % modulus


def field_sqrt(value, degree):
    """Return one exact square root in Q[U]/(U^degree+1), or None."""
    modulus = U**degree + 1
    value %= modulus
    if not value:
        return ZERO
    if degree == 1:
        rational = value[0]
        if rational < 0:
            return None
        num, den = int(rational.numerator), int(rational.denominator)
        a, b = isqrt(num), isqrt(den)
        return ONE * a / b if a * a == num and b * b == den else None

    a, b = split(value)
    half = degree // 2
    lower_modulus = U**half + 1
    if not b:
        # For (s+U*t)^2 with no odd component, either s=0 or t=0.
        s = field_sqrt(a, half)
        if s is not None:
            return interlace(s)
        t = field_sqrt(a * reciprocal(U, lower_modulus), half)
        return None if t is None else interlace(ZERO, t)

    # Norm(value) = (s^2 - U*t^2)^2 in lower-field coordinates.
    root_norm = field_sqrt(a * a - U * b * b, half)
    if root_norm is None:
        return None
    for sign in (1, -1):
        s = field_sqrt((a + sign * root_norm) / 2, half)
        if s:
            t = (b * reciprocal(2 * s, lower_modulus)) % lower_modulus
            result = interlace(s, t)
            assert result * result % modulus == value
            return result
    return None


def projective_roots(a, b, c, degree):
    """All roots of a*t^2+b*t*u+c*u^2; None denotes the projective point at infinity."""
    modulus = U**degree + 1
    if not a:
        assert b or c
        roots = [None]
        if b:
            roots.append((-c * reciprocal(b, modulus)) % modulus)
        return roots
    discriminant = (b * b - 4 * a * c) % modulus
    root = field_sqrt(discriminant, degree)
    if root is None:
        return []
    assert root * root % modulus == discriminant
    denominator = reciprocal(2 * a, modulus)
    roots = [(-b + root) * denominator % modulus]
    if root:
        roots.append((-b - root) * denominator % modulus)
    return roots


def run(n, prime):
    omega = next(r for r in range(2, prime) if pow(r, n, prime) == prime - 1)
    m = n // 2
    modulus = U**m + 1

    def rotate(v):
        return U * v[1] % modulus, v[0]

    def det(v, w):
        return (v[0] * w[1] - v[1] * w[0]) % modulus

    def tau(poly):
        return fmpq_poly([c if j % 2 == 0 else -c for j, c in enumerate(poly)])

    def anti(u, v):
        even, odd = split((u * tau(v) - tau(u) * v) % modulus)
        assert not even
        return odd

    def line_key(g):
        if not g[0]:
            return None
        return tuple(g[1] * reciprocal(g[0], modulus) % modulus)

    prices = {}

    def price(g):
        key = line_key(g)
        if key not in prices:
            poly = interlace(*g)
            den = int(poly.denom())
            coordinates = [int(poly[i] * den) for i in range(n)]
            content = gcd(*coordinates)
            generator = [v // content for v in coordinates]
            # Exact integer kernel intersecting the F-line with the native lattice.
            rows = line_basis(generator, prime, omega)
            word = tuple(shortest(rows))
            assert evaluate(word, omega, prime) == 0
            assert not det(g, (fmpq_poly(list(word[::2])), fmpq_poly(list(word[1::2]))))
            prices[key] = word
        return key, prices[key]

    rows = native_basis(n, prime, omega)
    reduced = basis(fmpz_mat(rows).lll(delta=0.75, eta=0.51, gram="exact"))
    incumbent = min(map(energy, reduced))
    seeds = [
        (i, (fmpq_poly(list(word[::2])), fmpq_poly(list(word[1::2]))))
        for i, word in enumerate(reduced)
        if energy(word) > incumbent
    ]
    source_cost = {i: energy(price(v)[1]) for i, v in seeds}
    # X^2 is an F-scalar, so these are all signed rotations at the F-line level.
    source_lines = {line_key(w) for _, v in seeds for w in (v, rotate(v))}
    stats = Counter()
    records = []

    for (i, v), (j, original_w) in combinations(seeds, 2):
        w = original_w
        for k in range(4):
            if k:
                w = rotate(w)
            stats["tested charts"] += 1
            if not det(v, w):
                continue
            stats["independent charts"] += 1
            # In the F-basis v,w, X has matrix proportional to [[a,b],[c,-a]].
            # For t fixed by tau, (a*t+b)/(c*t-a) belongs to E projectively
            # exactly when the binary quadratic below vanishes.
            a, b, c = det(rotate(v), w), det(rotate(w), w), det(v, rotate(v))
            roots = projective_roots(anti(a, c), anti(b, c), anti(a, b), m // 2)
            stats["projective E-roots"] += len(roots)
            for t in roots:
                g = (
                    v
                    if t is None
                    else tuple((interlace(t) * x + y) % modulus for x, y in zip(v, w))
                )
                for candidate in (g, rotate(g)):
                    assert not anti(det(v, candidate), det(w, candidate))
                key, word = price(g)
                records.append((i, j, k, t, key, word))

    # Unrestricted original SVP first runs here, after every chart and child price.
    minimum = energy(shortest(reduced))
    hits = [
        r
        for r in records
        if energy(r[5]) == minimum < min(source_cost[r[0]], source_cost[r[1]])
    ]
    outside = [r for r in hits if r[4] not in source_lines]
    assert outside
    i, j, k, t, _, word = outside[0]
    print(
        f"n={n} p={prime} omega={omega} original LLL cap={incumbent} "
        f"strictly longer source rows={len(seeds)}"
    )
    print(
        f"charts={stats['tested charts']} independent={stats['independent charts']} "
        f"quadratic roots={stats['projective E-roots']} distinct saturated lines priced={len(prices)}"
    )
    print(
        f"original minimum={minimum} root occurrences improving both sources={len(hits)} "
        f"outside every rotated source line={len(outside)}"
    )
    print(
        f"source row indices={i},{j} relative rotation={k} raw costs={energy(reduced[i])},{energy(reduced[j])} "
        f"source line minima={source_cost[i]},{source_cost[j]} E-parameter={t} word={word}"
    )
    return (
        omega,
        incumbent,
        minimum,
        len(seeds),
        stats["tested charts"],
        stats["independent charts"],
        stats["projective E-roots"],
        len(prices),
        len(hits),
        len(outside),
        i,
        j,
        k,
        word,
    )


if __name__ == "__main__":
    assert run(16, 577) == (
        33,
        4,
        4,
        6,
        60,
        58,
        14,
        11,
        2,
        2,
        11,
        15,
        3,
        (0, 0, 0, 0, 1, 0, 0, 0, -1, -1, 0, 0, 1, 0, 0, 0),
    )
    assert run(16, 4993) == (
        112,
        4,
        4,
        3,
        12,
        10,
        8,
        5,
        2,
        2,
        8,
        12,
        3,
        (-1, 0, 0, 0, 0, 0, 0, -1, 0, -1, 0, 0, 0, 0, 0, -1),
    )
