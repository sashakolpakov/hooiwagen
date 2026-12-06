"""Exact rounding for two-slope negacyclic graph lattices. Run with Python 3."""

from fractions import Fraction
from itertools import combinations, product
from math import prod
from random import Random

from self_dual_negacyclic import CUBE_GENERATOR, CUBE_MASK
from single_check_ternary_shell import jacobi_coefficients, root_of_order


def multiply(a, b):
    n = len(a)
    coefficients = [0] * (2*n)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                coefficients[i+j] += x*y
    return [coefficients[i] - coefficients[n+i] for i in range(n)]


def conjugate(a):
    return [a[0], *(-x for x in reversed(a[1:]))]


def substitute(a, exponent, offset=0):
    """Return X^offset a(X^exponent) in Z[X]/(X^n+1), for odd exponent."""
    n = len(a)
    result = [0] * n
    for i, coeff in enumerate(a):
        index = (offset + exponent*i) % (2*n)
        result[index % n] = coeff if index < n else -coeff
    return result


def add(a, b):
    return [x+y for x, y in zip(a, b)]


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def evaluate(a, root, p):
    value = 0
    for coeff in reversed(a):
        value = (value*root + coeff) % p
    return value


def jacobi_graph(n, packets):
    """Return the private generator and public CRT slopes, with independent twists."""
    a = [1] + [0]*(n-1)
    slopes = []
    for p, root, twist in packets:
        local = jacobi_coefficients(n, p, root)
        a = multiply(a, substitute(local, twist))
        for j in range(1, 2*n, 2):
            sign = 1 if j*twist % (2*n) < n else -1
            slopes.append((p, pow(root, j, p), sign))
    return a, slopes


def check_membership(x, y, slopes):
    for p, root, sign in slopes:
        assert (evaluate(y, root, p) - sign*evaluate(x, root, p)) % p == 0


def frame(a, modulus):
    n = len(a)
    scalar = [modulus] + [0]*(n-1)
    assert multiply(a, conjugate(a)) == scalar
    square_support = [i for i, x in enumerate(multiply(a, a)) if x % 2]
    j, = square_support
    b = substitute(conjugate(a), 1, offset=j)
    assert all((x-y) % 2 == 0 for x, y in zip(a, b))
    c = [(x+y)//2 for x, y in zip(a, b)]
    d = [(x-y)//2 for x, y in zip(a, b)]
    # For F = [[-d,-c],[c,d]], these are the diagonal and off-diagonal of F*F.
    assert add(multiply(conjugate(c), c), multiply(conjugate(d), d)) == scalar
    cross = multiply(conjugate(c), d)
    assert add(cross, conjugate(cross)) == [0]*n
    return c, d


def image(c, d, s, t):
    x = [-v for v in add(multiply(d, s), multiply(c, t))]
    return x, add(multiply(c, s), multiply(d, t))


def nearest(numerator, denominator):
    q, r = divmod(numerator, denominator)
    return q + (2*r > denominator), 2*r == denominator


def decode(c, d, modulus, target):
    """Accept two rows of integer numerators over a positive common denominator."""
    tx, ty, denominator = target
    c_star, d_star = conjugate(c), conjugate(d)
    u = subtract(multiply(c_star, ty), multiply(d_star, tx))
    v = subtract(multiply(d_star, ty), multiply(c_star, tx))
    period = denominator*modulus
    rounded = [nearest(z, period) for z in u+v]
    n = len(c)
    coordinates = [k for k, _ in rounded]
    x, y = image(c, d, coordinates[:n], coordinates[n:])
    physical = sum((denominator*z-w)**2 for z, w in zip(x+y, tx+ty))
    dual = sum((period*k-w)**2 for k, w in zip(coordinates, u+v))
    assert dual == modulus*physical
    ties = 2**sum(tied for _, tied in rounded)
    return x, y, Fraction(physical, denominator**2), ties


def exhaustive_prime_graph(n, p, slopes, targets):
    """Enumerate first-row residue words and independently minimize all lifts."""
    # Negacyclic inverse DFT recovers the public multiplier from its slot signs.
    inverse_n = pow(n, -1, p)
    h = [inverse_n * sum(sign*pow(root, -i, p) for _, root, sign in slopes) % p
         for i in range(n)]
    assert all(evaluate(h, root, p) == sign % p for _, root, sign in slopes)
    prices = []
    for tx, ty, denominator in targets:
        tables = []
        for value in tx+ty:
            table = []
            for residue in range(p):
                q = (value-denominator*residue) // (denominator*p)
                gaps = [(value-denominator*(residue+k*p))**2 for k in (q, q+1)]
                table.append((min(gaps), gaps.count(min(gaps))))
            tables.append(table)
        prices.append(tables)
    best = [None]*len(targets)
    counts = [0]*len(targets)
    for x in product(range(p), repeat=n):
        word = (*x, *(v % p for v in multiply(h, x)))
        for i, tables in enumerate(prices):
            lifts = [table[r] for table, r in zip(tables, word)]
            cost = sum(value for value, _ in lifts)
            if best[i] is None or cost < best[i]:
                best[i], counts[i] = cost, 0
            if cost == best[i]:
                counts[i] += prod(count for _, count in lifts)
    return [(Fraction(cost, denominator**2), count)
            for cost, count, (_, _, denominator) in zip(best, counts, targets)]


def diffuse_target(n, modulus):
    random = Random(20261205+n+modulus)
    denominator = 11
    rows = [[random.randrange(-3*modulus, 3*modulus+1) for _ in range(n)]
            for _ in range(2)]
    return rows[0], rows[1], denominator


def run_jacobi(n, packets, exhaustive=False):
    modulus = prod(p for p, _, _ in packets)
    a, slopes = jacobi_graph(n, packets)
    c, d = frame(a, modulus)
    # Both frame columns satisfy all public slopes. Their rotations do too.
    check_membership([-v for v in d], c, slopes)
    check_membership([-v for v in c], d, slopes)
    targets = [diffuse_target(n, modulus)]
    if exhaustive:
        targets.extend([([-v for v in d], c, 2),
                        ([-v for v in add(c, d)], add(c, d), 2)])
        reference = exhaustive_prime_graph(n, modulus, slopes, targets)
    for i, target in enumerate(targets):
        x, y, cost, count = decode(c, d, modulus, target)
        check_membership(x, y, slopes)
        if exhaustive:
            assert (cost, count) == reference[i]
            assert count == (1, 2, 4)[i]
        print(f"n={n} Q={modulus} target={i} squared_distance={cost} "
              f"closest_vectors={count} verified_slots={len(slopes)}")


def check_weight_nine():
    n, p, root = 32, 193, 94
    a = list(CUBE_GENERATOR)
    assert multiply(a, conjugate(a)) == [p] + [0]*(n-1)
    positive = {(-j if CUBE_MASK >> i & 1 else j) % (2*n)
                for i, j in enumerate(range(1, n, 2))}
    slopes = [(p, pow(root, j, p), 1 if j in positive else -1)
              for j in range(1, 2*n, 2)]
    k = [v % 2 for v in multiply(a, a)]
    assert sum(k) == 9
    # Columns of the binary check t-k*s. No lift of squared length below
    # four can use a coefficient of magnitude two or repeat a position.
    columns = [sum((v % 2) << j for j, v in enumerate(substitute(k, 1, offset=i)))
               for i in range(n)] + [1 << i for i in range(n)]
    assert all(columns) and len(set(columns)) == 2*n
    column_set = set(columns)
    assert all(x ^ y not in column_set for x, y in combinations(columns, 2))
    x, y = [-v for v in a], a  # (s,t)=(2,0) supplies a word at the bound.
    check_membership(x, y, slopes)
    minimum = sum(v*v for v in x+y)
    assert minimum == 2*p
    print(f"n={n} Q={p} binary_weight={sum(k)} squared_minimum={minimum}")


if __name__ == "__main__":
    run_jacobi(4, [(17, root_of_order(17, 8), 1)], exhaustive=True)
    run_jacobi(4, [(17, root_of_order(17, 8), 1), (41, root_of_order(41, 8), 5)])
    check_weight_nine()
    run_jacobi(512, [(12289, 10302, 1)])
    run_jacobi(1024, [(12289, 1945, 1)])
