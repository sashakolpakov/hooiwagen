"""Classical affine real-projective residue windows on a native split prime.

Use all six ordered pairs from the first three native LLL rows above the
input cap. The offset c is the first row of the pair. The direction s is a
centered real-unit reencoding of the second row modulo a power of two.
The fixtures and three-row pool were selected retrospectively; the window
search receives no minimum or specified pair. The same encoding preserves
the affine modular window of the two known source rows.

The homogenized lattice consists of (x,t) with t integral and totally real,
x native and x-t*c in s*O_real+M*R. Two independent short points give an
exactly certified affine line. The replay exhausts bounded integer points
on that line, then tests their modular membership. An independent whole-ball
join is called only after window selection. Requires python-flint.
"""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import floor, isqrt, prod

from flint import fmpq_mat, fmpz_mat

from cm_reflection_targets import conjugate, fixed_equation, multiply
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from projective_dyadic_window import (
    contains, original_line, real_basis, reencode, units, window_basis,
)
from skew_product_path_basis import direct_ball


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def homogeneous_basis(c, s, modulus, p, root):
    n = len(c)
    zero = (0,) * n
    real = real_basis(n)
    generators = [(multiply(c, b), b) for b in real]
    generators.extend((multiply(s, b), zero) for b in real)
    generators.extend((tuple(modulus * x for x in e), zero) for e in units(n))
    # The leading coordinate imposes evaluation of x only, independently of t.
    lifted = [(evaluate(x, root, p), *x, *t) for x, t in generators]
    lifted.append((p, *zero, *zero))
    h = fmpz_mat(lifted).hnf()
    basis = fmpz_mat([row[1:] for row in h.tolist() if not row[0] and any(row[1:])])
    assert basis.nrows() == n + n // 2
    return basis


def certificate(c, basis, budget, modulus):
    n = len(c)
    short, change = basis.lll(gram="exact", transform=True)
    assert abs(change.det()) == 1 and change * basis == short
    rows = sorted((tuple(map(int, row)) for row in short.tolist()), key=energy)
    # Use two points with nonrational real last coordinates for the certificate.
    # Keep literal t=+/-1 readouts separately as a simpler comparison.
    one = units(n)[0]
    literal = {tuple(row[n] * x for x in row[:n]) for row in rows
               if tuple(row[n:]) in (one, tuple(-x for x in one))}
    nonrational = [row for row in rows if any(row[n + 1:])]
    for first, second in combinations(nonrational, 2):
        x, t = first[:n], first[n:]
        y, u = second[:n], second[n:]
        a = subtract(multiply(u, x), multiply(t, y))
        if not any(a):
            continue
        b = fixed_equation(x, y, 0)
        # D(f,1)=b + f*bar(a)-a*bar(f). It vanishes mod M since the
        # three points lie in the modular span of (c,1) and (s,0).
        height = max(map(abs, b))
        cap = max(budget, energy(c))
        if height >= modulus or (modulus - height)**2 <= 4 * cap * energy(a):
            continue
        assert all(v + w == 0 for v, w in zip(b, fixed_equation(c, a, 0)))
        return a, (first, second), height, literal
    raise ArithmeticError("the reduced rows did not certify a useful affine slice")


def rational(value):
    return Fraction(int(value.numerator), int(value.denominator))


def coordinate_interval(center, radius_squared):
    den, num = center.denominator, center.numerator
    reach = isqrt(floor(radius_squared * den**2))
    return range(-((reach - num) // den), (num + reach) // den + 1)


def price_affine(c, a, budget, p, root, tuple_limit=100_000):
    # If f=c+z*U then z=f*U^T*G^-1-c*U^T*G^-1. Cauchy bounds the
    # deviation of z_i from that rational center by sqrt(B*(G^-1)_{ii}).
    U = original_line(a, p, root).lll(gram="exact")
    Ginv = fmpq_mat(U * U.transpose()).inv()
    centers = -fmpq_mat([list(c)]) * fmpq_mat(U.transpose()) * Ginv
    intervals = [coordinate_interval(rational(centers[0, j]), budget * rational(Ginv[j, j]))
                 for j in range(U.nrows())]
    tested = prod(map(len, intervals))
    if tested > tuple_limit:
        raise ArithmeticError(f"affine coefficient box has {tested} tuples")
    columns = list(zip(*(tuple(map(int, r)) for r in U.tolist())))
    words = set()
    for z in product(*intervals):
        f = tuple(d + sum(v * h for v, h in zip(z, col)) for d, col in zip(c, columns))
        if 0 < energy(f) <= budget:
            assert evaluate(f, root, p) == 0 and not any(fixed_equation(subtract(f, c), a, 0))
            words.add(f)
    return words, tested


def replay():
    n, p, root = 16, 99_713, 43_978
    rows = [tuple(r) for r in reduce_rows(native_basis(n, p, root), .99)]
    incumbent = min(map(energy, rows))
    budget = incumbent - 1
    modulus = 1 << (128 * n * budget).bit_length()
    sources = [(i, r) for i, r in enumerate(rows) if energy(r) > budget][:3]
    records = []
    for (i, c), (j, direction) in permutations(sources, 2):
        s = reencode(direction, modulus)
        basis = homogeneous_basis(c, s, modulus, p, root)
        a, points, height, literal = certificate(c, basis, budget, modulus)
        words, tested = price_affine(c, a, budget, p, root)
        # c is native. A difference f-c belongs to this HNF exactly when f
        # is in the specified affine modular window, including its native check.
        difference_basis = window_basis(s, modulus, p, root)
        hits = {f for f in words if contains(difference_basis, subtract(f, c))}
        assert not any(fixed_equation(a, direction, 0))
        for point in points:
            x, t = point[:n], point[n:]
            assert conjugate(t) == t and evaluate(x, root, p) == 0
            assert contains(difference_basis, subtract(x, multiply(t, c)))
        records.append((i, j, c, a, difference_basis, words, hits, tested, points, height, literal))

    ref = direct_ball(n, p, root, budget)
    minimum = min(map(energy, ref))
    winners = {f for f in ref if energy(f) == minimum}
    acquired = set()
    total = 0
    for i, j, c, a, W, words, hits, tested, points, height, literal in records:
        assert words == {f for f in ref if not any(fixed_equation(subtract(f, c), a, 0))}
        assert hits == {f for f in ref if contains(W, subtract(f, c))}
        acquired.update(hits & winners)
        total += tested
        if hits:
            assert all(multiply(f, point[n:]) != point[:n] for point in points for f in hits)
            assert hits <= literal
            print("pair", (i, j), "homogeneous row energies", tuple(map(energy, points)),
                  "wedge height", height, "direction energy", energy(a), "box tuples", tested,
                  "verified energies", sorted(map(energy, hits)))
            print("Neither certificate point normalizes to the winner;"
                  " a separate unit-denominator LLL row gives it directly.")
    fresh = {f for f in acquired if all(any(fixed_equation(f, r, 0)) for r in rows)}
    assert incumbent == 10 and minimum == 8 and len(winners) == 32 and len(fresh) == 1
    # Exact limitation of the homogeneous comparison: rotation by X^4
    # does place the same minimum on a homogeneous source line.
    f = min(fresh)
    rotated = tuple(-x for x in f[-4:]) + f[:-4]
    assert any(not any(fixed_equation(rotated, row, 0)) for row in rows)
    print("PASS", (n, p, root), "M", modulus, "incumbent", incumbent, "cap", budget,
          "windows", len(records), "rank per homogeneous LLL", basis.nrows())
    print("rank-eight boxes", total, "tuples; recovered", len(acquired),
          "of", len(winners), "minima;", len(fresh), "outside all 16 homogeneous source lines")
    print("verified word", f, "; its fourth rotation lies on a homogeneous source line")


if __name__ == "__main__":
    replay()
