"""Parity of quadratic systems on affine F_13 slices by character sums."""

from collections import Counter
from itertools import combinations, product
from random import Random


P = 13
HALF = 7
# ord_13(2)=12, so GF(2)[Z]/(1+Z+...+Z^12) is a field.
# Only additions of character values are used. Addition is bitwise XOR.
CHARACTER = [1 << i for i in range(12)] + [(1 << 12)-1]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def rref(rows, width):
    """Rows encode homogeneous or inhomogeneous equations, constant last."""
    data = [[x % P for x in row] for row in rows]
    pivots = []
    for j in range(width):
        index = len(pivots)
        pivot = next((i for i in range(index, len(data)) if data[i][j]), None)
        if pivot is None:
            continue
        data[index], data[pivot] = data[pivot], data[index]
        value = pow(data[index][j], -1, P)
        data[index] = [x*value % P for x in data[index]]
        for i, row in enumerate(data):
            if i != index and row[j]:
                data[i] = [(x-row[j]*y) % P for x, y in zip(row, data[index])]
        pivots.append(j)
    if any(row[-1] for row in data[len(pivots):]):
        return None
    return data[:len(pivots)], pivots


def affine_domain(rows, dimension):
    reduced = rref(rows, dimension)
    if reduced is None:
        return None
    rows, pivots = reduced
    origin = [0] * dimension
    for row, j in zip(rows, pivots):
        origin[j] = -row[-1] % P
    basis = []
    for j in range(dimension):
        if j in pivots:
            continue
        v = [0]*dimension
        v[j] = 1
        for row, i in zip(rows, pivots):
            v[i] = -row[j] % P
        basis.append(v)
    return origin, basis


def terms(n):
    return [(i, j) for i in range(n) for j in range(i, n)]


def coefficients(f, n):
    indices = terms(n)
    zero = [0]*n
    unit = [[int(i == j) for i in range(n)] for j in range(n)]
    c = f(zero) % P
    plus = [f(v) for v in unit]
    minus = [f([-x for x in v]) for v in unit]
    linear = [(a-b)*HALF % P for a, b in zip(plus, minus)]
    quad = []
    for i, j in indices:
        if i == j:
            quad.append((plus[i]+minus[i]-2*c)*HALF % P)
        else:
            v = [x+y for x, y in zip(unit[i], unit[j])]
            quad.append((f(v)-plus[i]-plus[j]+c) % P)
    return quad + linear + [c]


def value(row, v):
    monomials = [v[i]*v[j] for i, j in terms(len(v))]
    return (dot(row, monomials + list(v) + [1])) % P


def restrict(row, origin, basis):
    def restricted(v):
        point = [x+sum(t*direction[i] for t, direction in zip(v, basis))
                 for i, x in enumerate(origin)]
        return value(row, point)
    return coefficients(restricted, len(basis))


def character_sum(row, n, stats):
    """Translation along a radical or one surviving reflection fixed point."""
    indices = terms(n)
    linear = row[len(indices):-1]
    hessian = [[0]*n for _ in range(n)]
    for (i, j), c in zip(indices, row):
        hessian[i][j] += c
        hessian[j][i] += c
    stationary = affine_domain([r+[b] for r, b in zip(hessian, linear)], n)
    stats["characters"] += 1
    if stationary is None:
        stats["radical translates"] += 1
        return 0
    center, radical = stationary
    if radical:
        stats["singular stationary"] += 1
    return CHARACTER[value(row, center)]


def parity(dimension, equations, affine, stats):
    rows = [coefficients(f, dimension) for f in equations]
    while True:
        domain = affine_domain(affine, dimension)
        if domain is None:
            stats["inconsistent affine systems"] += 1
            return 0
        origin, basis = domain
        if len(basis) < dimension:
            stats["dimensions eliminated"] += dimension-len(basis)
            rows = [restrict(row, origin, basis) for row in rows]
            dimension = len(basis)
        quadratic_width = len(terms(dimension))
        reduced = rref(rows, quadratic_width+dimension)
        if reduced is None:
            stats["inconsistent polynomial combinations"] += 1
            return 0
        rows, pivots = reduced
        affine = [row[quadratic_width:] for row, j in zip(rows, pivots)
                  if j >= quadratic_width]
        if not affine:
            break
        rows = [row for row, j in zip(rows, pivots) if j < quadratic_width]
        stats["affine descent rounds"] += 1
    if not rows:
        return 1  # Every point in the affine domain survives, an odd count.
    answer = 0
    for weights in product(range(P), repeat=len(rows)):
        joint = [dot(weights, column) % P for column in zip(*rows)]
        answer ^= character_sum(joint, dimension, stats)
    assert answer in (0, 1)
    return answer


def direct(dimension, equations, affine):
    return sum(all((dot(row[:-1], v)+row[-1]) % P == 0 for row in affine)
               and all(f(v) % P == 0 for f in equations)
               for v in product(range(P), repeat=dimension))


def affine_audit():
    rng = Random(29)
    stats = Counter()
    tests = []
    tests.append((4, [lambda z: z[0]*z[1], lambda z: z[0]*z[1]+z[0],
                      lambda z: z[0]*z[2]+z[1], lambda z: z[2]**2-1],
                  [[0, 0, 0, 1, -7]]))
    tests.extend([(2, [lambda z: z[0]**2+z[1]], []),
                  (2, [lambda z: z[0]**2], []),
                  (2, [lambda z: z[0]*z[1], lambda z: z[0]*z[1]+1], []),
                  (3, [], [[1, 2, 3, -4], [2, 4, 6, -7]]),
                  (3, [], [[1, 2, 3, -4], [0, 1, 2, -2]])])
    for n in (1, 2, 3):
        for repetition in range(8):
            width = len(terms(n))+n+1
            rows = [[rng.randrange(P) for _ in range(width)]
                    for _ in range(1+repetition % 2)]
            equations = [lambda z, row=row: value(row, z) for row in rows]
            pins = [[rng.randrange(P) for _ in range(n+1)]
                    for _ in range(repetition % (n+1))]
            tests.append((n, equations, pins))
    for n, eq, pins in tests:
        assert parity(n, eq, pins, stats) == direct(n, eq, pins) % 2
    assert stats["affine descent rounds"] >= 2 and stats["radical translates"]
    assert stats["singular stationary"] and stats["inconsistent polynomial combinations"]
    print("affine/quadratic systems", len(tests), "exhaustive field points",
          sum(P**n for n, _, _ in tests), "work", dict(stats))


def native_audit():
    # Four binary physical positions in Z[X]/(X^8+1), p=17, omega=3.
    sites = [0, 1, 4, 6]
    original = [pow(3, j, 17) for j in sites]
    centered = [x if x <= 8 else x-17 for x in original]
    assert centered == [1, 3, -4, -2]
    # This integer score stays in [-6,4], so zero in F13 tests native exactly.
    assert sum(min(x, 0) for x in centered) > -P
    assert sum(max(x, 0) for x in centered) < P
    binary = [lambda z, j=j: z[j]*(z[j]-1) for j in range(4)]
    # Gaussian coordinate a_0+5 b_0, since X^4=i=5 modulo 3+2i.
    gaussian = [1, 0, 5, 0]
    stats = Counter()
    occupied = []
    cube = list(product(range(2), repeat=4))
    all_native = [z for z in cube if dot(original, z) % 17 == 0]
    assert parity(4, binary, [centered+[0]], stats) == len(all_native) % 2
    assert stats["characters"] and stats["singular stationary"] and stats["radical translates"]
    tested = 1
    for grade in range(1, 5):
        unfiltered = [z for z in cube if sum(z) == grade and dot(original, z) % 17 == 0]
        conditions = [centered+[0], [1]*4+[-grade]]
        assert parity(4, binary, conditions, stats) == len(unfiltered) % 2
        tested += 1
        for key in range(P):
            fiber = [z for z in unfiltered if dot(gaussian, z) % P == key]
            constraints = conditions + [gaussian+[-key]]
            count_bit = parity(4, binary, constraints, stats)
            tested += 1
            assert count_bit == len(fiber) % 2
            bits = []
            for j in range(4):
                pin = [int(i == j) for i in range(4)] + [-1]
                bit = parity(4, binary, constraints + [pin], stats)
                assert bit == sum(z[j] for z in fiber) % 2
                bits.append(bit)
                tested += 1
            if count_bit:
                candidate = tuple(bits)
                assert candidate in fiber
                occupied.append((grade, key, tuple(sites[i] for i, b in enumerate(bits) if b)))
    assert occupied == [(3, 6, (0, 1, 4))]
    # Independent lower bound in all eight original integer coordinates.
    below = 0
    for weight in (1, 2):
        for support in combinations(range(8), weight):
            for signs in product((-1, 1), repeat=weight):
                assert sum(t*pow(3, j, 17) for t, j in zip(signs, support)) % 17
                below += 1
    print("native (8,17,3), four binary physical sites", sites, "bit prices", tested,
          "occupied (energy, Gaussian digit, support)", occupied,
          "original lower-shell words excluded", below, "work", dict(stats))


if __name__ == "__main__":
    assert next(k for k in range(1, 13) if pow(2, k, P) == 1) == 12
    affine_audit()
    native_audit()
