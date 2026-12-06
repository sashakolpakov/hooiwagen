"""Three specialization disks recover reciprocal origins of a repeated local factor."""

from itertools import permutations, product
from math import comb

from flint import fmpq_poly, fmpz_mat, nmod_mat
from isometric_intersection_fold import line_basis, native_basis, shortest
from local_reciprocal_factor import Local, linear_solve, price
from rational_control_line_cuts import audit, basis, energy

ZERO, ONE, Y = (0, 0), (1, 0), (0, 1)
DIGITS = list(product(range(5), repeat=2))


def scale(a, k, ring):
    return k * a[0] % ring.q, k * a[1] % ring.q


def neg(a, ring):
    return scale(a, -1, ring)


def invert(a, ring):
    norm = (a[0] ** 2 - ring.i * a[1] ** 2) % ring.q
    return scale((a[0], -a[1]), pow(norm, -1, ring.q), ring)


def evaluate(coeffs, x, ring):
    total = ZERO
    for c in reversed(coeffs):
        total = ring.add(ring.mul(total, x), c)
    return total


def valuation(a, exponent):
    for k in range(exponent):
        if a[0] % (5 ** (k + 1)) or a[1] % (5 ** (k + 1)):
            return k
    return exponent


def matrix_form(coeffs, degree, ring):
    mat = [[ZERO] * (degree + 1) for _ in range(degree + 1)]
    for j in range(degree + 1):
        mat[j][j] = (coeffs[j], 0)
    cursor = degree + 1
    for j in range(degree + 1):
        for k in range(j + 1, degree + 1):
            a, b = coeffs[cursor : cursor + 2]
            mat[j][k], mat[k][j] = (a, b), (a, -b % ring.q)
            cursor += 2
    return mat


def supplied_equation(ring):
    # This constructs the test input only. The readout below receives G alone.
    native_center = ring.read((2, -1))
    a, b = native_center
    values = []
    for k in range(5):
        v = ring.add(a, scale(ring.mul(Y, b), k, ring)), ring.add(b, scale(a, k, ring))
        values.append(ring.features(v, 1))
    values.append(ring.features((ring.mul(Y, b), a), 1))
    rest = linear_solve([r[1:] for r in values], [-r[0] for r in values], ring.q)
    assert rest is not None
    h = [1, *rest]
    delta = [0, 1, 1, 1]
    k = [(v + 5 * d) % ring.q for v, d in zip(h, delta)]
    assert k != h and h == [v % ring.q for v in h]
    g = ring.multiply_forms(h, k)
    assert [v % 5 for v in g] == Local(5, ring.i).multiply_forms(h, h)
    return g


def specialization_disks(polynomial, ring, s, t):
    """Return exactly the level-t residue disks with a root modulo 5^s."""
    small = Local(5, ring.i)
    result, active, tested = set(), [(ZERO, 0)], 0
    while active:
        center, k = active.pop()
        # Expand in the new variable Z via w=center+5^k Z.
        translated = []
        for j in range(len(polynomial)):
            shifted = [
                scale(polynomial[i], comb(i, j), ring)
                for i in range(j, len(polynomial))
            ]
            translated.append(
                scale(evaluate(shifted, center, ring), 5 ** (k * j), ring)
            )
        order = min(valuation(v, s) for v in translated)
        if order == s:
            assert k >= t
            result.add(tuple(x % (5**t) for x in center))
            continue
        assert k < s
        reduced = [(a // (5**order) % 5, b // (5**order) % 5) for a, b in translated]
        for digit in DIGITS:
            tested += 1
            if evaluate(reduced, digit, small) == ZERO:
                active.append(
                    ((center[0] + 5**k * digit[0], center[1] + 5**k * digit[1]), k + 1)
                )
    assert len(result) <= len(polynomial) - 1
    return sorted(result), tested


def det3(mat, ring):
    val = ZERO
    for p in permutations(range(3)):
        a = ONE
        for i, col in enumerate(p):
            a = ring.mul(a, mat[i][col])
        sign = (-1) ** sum(p[j] > p[k] for j in range(3) for k in range(j + 1, 3))
        val = ring.add(val, scale(a, sign, ring))
    return val


def interpolate(zs, ws, ring):
    if len({(a % 5, b % 5) for a, b in ws}) < 3:
        return None
    rows = [[z, ONE, neg(ring.mul(z, w), ring), neg(w, ring)] for z, w in zip(zs, ws)]
    params = []
    for k in range(4):
        minor = [[v for j, v in enumerate(row) if j != k] for row in rows]
        params.append(scale(det3(minor, ring), (-1) ** k, ring))
    unit = next(v for v in params if valuation(v, 1) == 0)
    a, b, c, d = [ring.mul(v, invert(unit, ring)) for v in params]
    assert valuation(ring.add(ring.mul(a, d), neg(ring.mul(b, c), ring)), 1) == 0
    for z, w in zip(zs, ws):
        assert evaluate([b, a], z, ring) == ring.mul(w, evaluate([d, c], z, ring))
    return a, b, c, d


def graph_origins(params, ring, t):
    a, b, c, d = params
    # Eliminate the second projective coordinate using phi(z) phi(Y/z)=-Y.
    top = ring.add(ring.mul(a, b), ring.mul(Y, ring.mul(c, d)))
    middle = ZERO
    for x, weight in ((a, Y), (b, ONE), (c, ring.mul(Y, Y)), (d, Y)):
        middle = ring.add(middle, ring.mul(weight, ring.mul(x, x)))
    polynomial = [ring.mul(Y, top), middle, top]
    small = Local(5, ring.i)
    discriminant = ring.add(
        ring.mul(middle, middle), scale(ring.mul(polynomial[0], top), -4, ring)
    )
    if valuation(discriminant, 1):
        return set(), 0
    choices = [(digit, False) for digit in DIGITS] + [(ZERO, True)]
    output = set()
    count = 0
    for start, infinity in choices:
        coeffs = polynomial[::-1] if infinity else polynomial
        if evaluate(coeffs, start, small) != ZERO:
            continue
        count += 1
        z = start
        for j in range(1, t):
            local = Local(5 ** (j + 1), ring.i)
            candidates = [local.add(z, scale(h, 5**j, local)) for h in DIGITS]
            good = [h for h in candidates if evaluate(coeffs, h, local) == ZERO]
            assert len(good) == 1
            z = good[0]
        x, y = (ONE, z) if infinity else (z, ONE)
        X, W = (x[0], -x[1]), (y[0], -y[1])
        lhs = ring.mul(ring.add(ring.mul(a, x), ring.mul(b, y)), W)
        rhs = ring.mul(ring.add(ring.mul(c, x), ring.mul(d, y)), X)
        if lhs == rhs:
            output.add((x, y))
    return output, count


def decode(g, ring, s, t):
    assert s > 2 * (t - 1)
    mat = matrix_form(g, 2, ring)
    zs, disks, tested = [], [], 0
    for z in DIGITS:
        polynomial = [evaluate([row[j] for row in mat], z, ring) for j in range(3)]
        # This testable choice excludes the infinity root in the specialization.
        if valuation(polynomial[-1], 1):
            continue
        ds, checks = specialization_disks(polynomial, ring, s, t)
        if ds:
            zs.append(z)
            disks.append(ds)
        tested += checks
        if len(zs) == 3:
            break
    assert len(zs) == 3
    low = Local(5**t, ring.i)
    maps, outputs, transverse_roots = set(), set(), 0
    for ws in product(*disks):
        coeff = interpolate(zs, ws, low)
        if coeff is not None:
            maps.add(coeff)
    for coeff in maps:
        candidates, count = graph_origins(coeff, low, t)
        transverse_roots += count
        outputs.update(candidates)
    return zs, disks, tested, len(maps), transverse_roots, sorted(outputs)


def learned_equation(ring):
    """Recover a primitive relation on two almost-coincident native path sets by HNF."""
    x = fmpq_poly([0, 1])
    words = []
    for branch, center in enumerate((2 - x, (2 - x) * (1 + 5 * x))):
        for k, multiplier in enumerate([1 + j * x for j in range(5)] + [x]):
            perturb = (
                257
                * ring.q
                * (
                    x ** ((2 * k + 1 + branch) % 8)
                    + (k + 1) * x ** ((3 * k + 2 + branch) % 8)
                )
            )
            word = (center * multiplier + perturb) % (x**8 + 1)
            words.append(tuple(int(word[j]) for j in range(8)))
    assert all(sum(c * 2**j for j, c in enumerate(word)) % 257 == 0 for word in words)

    def primitive_relations(degree):
        rows = [ring.features(ring.read(w), degree) for w in words]
        transposed = list(zip(*rows))
        equations = transposed + [
            tuple(ring.q * int(j == i) for j in range(len(rows)))
            for i in range(len(rows))
        ]
        hnf, transform = fmpz_mat(equations).hnf(transform=True)
        out = []
        for zero, lifts in zip(basis(hnf), basis(transform)):
            if any(zero):
                continue
            g = lifts[: len(transposed)]
            pivot = next((v for v in g if v % 5), None)
            if pivot is not None:
                g = [v * pow(pivot, -1, ring.q) % ring.q for v in g]
                assert all(
                    sum(c * y for c, y in zip(row, g)) % ring.q == 0 for row in rows
                )
                out.append(g)
        return out

    linear = primitive_relations(1)
    quadratics = primitive_relations(2)
    assert not linear and quadratics
    splitring = Local(65537, 16**2)
    rank = nmod_mat(
        [splitring.features(splitring.read(w), 2) for w in words], 65537
    ).rank()
    assert rank == 9
    small = Local(5, ring.i)
    chosen = [v % 5 for v in quadratics[0]]

    def projective_key(coeffs):
        pivot = next((v for v in coeffs if v % 5), None)
        if pivot is None:
            return None
        return tuple(v * pow(pivot, -1, 5) % 5 for v in coeffs)

    normalized = projective_key(chosen)
    assert normalized is not None
    square_keys = {
        projective_key(small.multiply_forms(h, h)) for h in product(range(5), repeat=4)
    }
    assert normalized in square_keys
    source_min = min(energy(shortest(line_basis(w, 257, 2))) for w in words)
    return quadratics[0], len(words), rank, source_min


def run():
    s, t = 5, 3
    precision = 5**s
    i = next(k for k in range(2, precision, 5) if (k * k + 1) % precision == 0)
    ring, low = Local(precision, i), Local(5**t, i)
    import sys

    if sys.argv[1:] == ["--learn"]:
        g, records, rank, source_min = learned_equation(ring)
        print(
            f"learned G from {records} native records; no primitive linear equation; "
            f"global quadratic rank={rank}; residual scalar square certified; source line cost={source_min}"
        )
    else:
        g = supplied_equation(ring)
    zs, disks, trials, maps, roots, slopes = decode(g, ring, s, t)
    cap = min(map(energy, basis(fmpz_mat(native_basis(8, 257, 2)).lll())))
    answers = [price(v, low, cap) for v in slopes]
    witnesses = [w for _, w in answers if w is not None]
    ground = audit(8, 257, 2, cap)
    assert witnesses and all(w in ground for w in witnesses)
    print(f"s={s} t={t} i={i} probes={zs} root disks={[len(v) for v in disks]}")
    print(
        f"specialization digit tests={trials} fitted maps={maps} transverse roots={roots}"
    )
    print(f"distinct physical slopes={len(slopes)} actual branch prices={answers}")
    print(f"verified ground words={len(ground)}")


if __name__ == "__main__":
    run()
