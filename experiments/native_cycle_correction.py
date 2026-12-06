"""Exact half-degree affine correction with a native negacyclic carry.

Run: python3 experiments/native_cycle_correction.py
Only Python's standard library is required.

Let t=k(1-Y), z=a-t*b. For a SUPPLIED integer projection z, minimize
    ||z+k(1-Y)b||^2 + ||b||^2,  b in Z[Y]/(Y^m+1).
If k(1-omega^2)=-omega mod p and z(omega^2)=0, the decoded original
word a(X^2)+X*b(X^2) belongs to (p,X-omega). This solves the affine
correction for that z; it supplies no search over the projected ideal.

The continuous center y solves (I+k^2 Delta^T Delta)y=-k Delta^T z,
Delta=I-Y. Exact rational elimination is used only for this center. A
signed-cycle dynamic program then uses integer-scaled ORIGINAL costs.
Its labels are all integers in [y_i-m/2,y_i+m/2]. This finite range is
complete, with no dependence on the numerical size of k or z:

If an optimal error e=b-y had max|e_i|>m/2, the ordered m magnitudes
and zero would have a gap >1/2. Shift every coordinate above this gap
one integer towards its center. Positive unary squares strictly fall.
For each signed edge, selecting neither or selecting two aligned errors
leaves its square fixed; selecting one reduces it (gap >1/2); selecting
two opposed errors reduces it (both magnitudes >1/2). Contradiction.
This argument works for any signed graph with positive unary squares.

There are at most m+1 labels per coordinate. Pinning the first label
leaves a chain; its DP and final signed wrap take O(m^4) integer operations
and O(m^3) storage with precomputed edges, with polynomial written bit complexity.
The implementation supports rational z and includes coefficient ties.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm
from random import Random
from time import perf_counter


def squared_norm(x):
    return sum(v*v for v in x)


def delta(x):
    """(1-Y)x, including the PLUS wrap in Z[Y]/(Y^m+1)."""
    return (x[0] + x[-1],) + tuple(x[i] - x[i-1] for i in range(1, len(x)))


def delta_transpose(x):
    return tuple(x[i] - x[i+1] for i in range(len(x)-1)) + (x[-1]+x[0],)


def linear_solve(matrix, rhs):
    """Exact rational elimination; the caller supplies an SPD matrix."""
    n = len(rhs)
    rows = [[F(v) for v in row] + [F(value)]
            for row, value in zip(matrix, rhs)]
    for j in range(n):
        assert rows[j][j] > 0
        for i in range(j+1, n):
            if rows[i][j]:
                factor = rows[i][j]/rows[j][j]
                rows[i][j] = F(0)
                for h in range(j+1, n+1):
                    rows[i][h] -= factor*rows[j][h]
    answer = [F(0)]*n
    for i in range(n-1, -1, -1):
        answer[i] = (rows[i][n] - sum(rows[i][j]*answer[j]
                                     for j in range(i+1, n)))/rows[i][i]
    return tuple(answer)


def continuous_center(z, k):
    m = len(z)
    columns = []
    for j in range(m):
        unit = tuple(int(i == j) for i in range(m))
        columns.append(delta(unit))
    matrix = [[int(i == j) + k*k*sum(columns[i][h]*columns[j][h]
                                    for h in range(m))
               for j in range(m)] for i in range(m)]
    rhs = tuple(-k*v for v in delta_transpose(z))
    y = linear_solve(matrix, rhs)
    assert tuple(sum(matrix[i][j]*y[j] for j in range(m))
                 for i in range(m)) == rhs
    return y


def ceil_fraction(x):
    return -((-x.numerator)//x.denominator)


@dataclass(frozen=True)
class Correction:
    a: tuple
    b: tuple
    center: tuple
    energy: F
    continuous_energy: F
    distance_squared: F
    label_counts: tuple
    transitions: int


def correct_projection(z, k):
    """Globally minimize the displayed affine energy for this supplied z."""
    z = tuple(map(F, z))
    assert z and isinstance(k, int)
    m = len(z)
    y = continuous_center(z, k)
    radius = F(m, 2)
    labels = [tuple(range(ceil_fraction(c-radius), (c+radius).__floor__()+1))
              for c in y]
    assert all(1 <= len(values) <= m+1 for values in labels)
    scale = lcm(*(c.denominator for c in z))
    zs = tuple(int(c*scale) for c in z)
    ks = k*scale
    unary = [[(scale*b)**2 for b in values] for values in labels]
    # Precompute edge costs; transition loops use only exact integer additions.
    edges = [None]
    for i in range(1, m):
        edges.append([[(zs[i] + ks*(b-previous))**2 + unary[i][j]
                       for j, b in enumerate(labels[i])]
                      for previous in labels[i-1]])
    best, witness, transitions = None, None, 0
    for first_index, first in enumerate(labels[0]):
        costs = [None]*len(labels[0])
        costs[first_index] = unary[0][first_index]
        parents = [None]
        for i in range(1, m):
            current, back = [], []
            for j in range(len(labels[i])):
                value, predecessor = None, None
                for h, old in enumerate(costs):
                    if old is None:
                        continue
                    candidate = old + edges[i][h][j]
                    transitions += 1
                    if value is None or candidate < value:
                        value, predecessor = candidate, h
                current.append(value)
                back.append(predecessor)
            costs = current
            parents.append(back)
        for last_index, last in enumerate(labels[-1]):
            old = costs[last_index]
            if old is None:
                continue
            value = old + (zs[0] + ks*(first+last))**2
            if best is None or value < best:
                best = value
                index, path = last_index, [last]
                for i in range(m-1, 0, -1):
                    index = parents[i][index]
                    path.append(labels[i-1][index])
                witness = tuple(reversed(path))
                assert witness[0] == first
    b = witness
    a = tuple(c + k*v for c, v in zip(z, delta(b)))
    q = squared_norm(a) + squared_norm(b)
    continuous = squared_norm(z) + k*sum(v*c for v, c in
                                         zip(delta_transpose(z), y))
    error = tuple(F(v)-c for v, c in zip(b, y))
    distance = squared_norm(error) + k*k*squared_norm(delta(error))
    assert q == F(best, scale*scale) == continuous + distance
    assert all(abs(e) <= radius for e in error)
    return Correction(a, b, y, q, continuous, distance,
                      tuple(map(len, labels)), transitions)


def evaluate(word, root, p):
    value = 0
    for c in reversed(word):
        assert F(c).denominator == 1
        value = (value*root + int(c)) % p
    return value


def brute_original(z, k):
    """Independent complete box: energy <=||z||^2 bounds every |b_i|."""
    cap = squared_norm(z)
    radius = isqrt(cap.numerator//cap.denominator)
    return min((squared_norm(tuple(c+k*d for c, d in zip(z, delta(b))))
                + squared_norm(b), b)
               for b in product(range(-radius, radius+1), repeat=len(z)))


def projection_for_center(y, k):
    """Construct a rational z with the requested arbitrary continuous center."""
    assert k
    rhs = tuple(-(a+k*k*b)/k for a, b in
                zip(y, delta_transpose(delta(y))))
    z, prefix, first = [], F(0), sum(rhs)/2
    for value in rhs:
        z.append(first-prefix)
        prefix += value
    return tuple(z)


def small_checks():
    rng, count, ties = Random(20261202), 0, 0
    tests = [(1, 0, (F(0),)), (1, 2, (F(1),)),
             (2, 1, (F(1), F(0))), (2, -1000003, (F(1), F(-1)))]
    for m in (1, 2, 3, 4):
        for _ in range(4):
            k = rng.choice((-3, -1, 0, 1, 2, 100003))
            z = tuple(F(rng.randrange(-2, 3), rng.choice((1, 2)))
                      for _ in range(m))
            tests.append((m, k, z))
    for m, k, z in tests:
        got = correct_projection(z, k)
        reference, _ = brute_original(z, k)
        assert got.energy == reference
        count += 1
    # Genuine nonzero translations, including exact nearest-point ties.
    for y, k in (((F(7, 2), F(-5, 2)), 2),
                 ((F(10, 3), F(-8, 3), F(4, 3)), -1),
                 ((F(1, 2),), 100003)):
        z = projection_for_center(y, k)
        got = correct_projection(z, k)
        assert got.center == y
        integer_shift = tuple(c.__floor__() for c in y)
        fractional = tuple(c-h for c, h in zip(y, integer_shift))
        # Independent Euclidean bound around a known translated integer point.
        cap = squared_norm(fractional) + k*k*squared_norm(delta(fractional))
        if len(y) == 1:
            # Here the metric is a positive scalar, so the two adjacent
            # integers are an independently complete comparison even for huge k.
            candidates = ((integer_shift[0],), (integer_shift[0]+1,))
        else:
            radius = isqrt(cap.numerator//cap.denominator)+2
            candidates = product(*(range(h-radius, h+radius+1)
                                   for h in integer_shift))
        values = []
        for b in candidates:
            error = tuple(F(v)-c for v, c in zip(b, y))
            values.append(squared_norm(error)+k*k*squared_norm(delta(error)))
        assert got.distance_squared == min(values)
        ties += int(values.count(min(values)) > 1)
        count += 1
    assert ties >= 2
    print(f'PASS {count} exact brute/translated comparisons, ties={ties}')


def native_check(n, p, omega, a, b, name):
    m = n//2
    assert len(a) == len(b) == m and pow(omega, n, p) == p-1
    eta = omega*omega % p
    k = -omega*pow(1-eta, -1, p) % p
    if 2*k > p:
        k -= p
    assert (k*(1-eta)+omega) % p == 0
    original = tuple(v for pair in zip(a, b) for v in pair)
    assert evaluate(original, omega, p) == 0
    z = tuple(c-k*v for c, v in zip(a, delta(b)))
    assert evaluate(z, eta, p) == 0
    started = perf_counter()
    got = correct_projection(z, k)
    decoded = tuple(v for pair in zip(got.a, got.b) for v in pair)
    assert evaluate(decoded, omega, p) == 0
    assert got.energy <= squared_norm(original)
    assert tuple(c-k*v for c, v in zip(got.a, delta(got.b))) == z
    sparse = [(i, int(c)) for i, c in enumerate(decoded) if c]
    print(f'PASS {name}: n={n}, k={k}, supplied energy={squared_norm(original)}, '
          f'corrected={got.energy}, labels<={max(got.label_counts)}, '
          f'transitions={got.transitions}, seconds={perf_counter()-started:.3f}')
    print(f'  original-membership checked; corrected word={sparse}')
    return got


def native_checks():
    rng = Random(71)
    for n, p, omega in ((8, 97, 8), (16, 97, 19)):
        m = n//2
        for trial in range(2):
            a = [rng.randrange(-2, 3) for _ in range(m)]
            b = [rng.randrange(-2, 3) for _ in range(m)]
            value = (evaluate(a, omega*omega % p, p)
                     + omega*evaluate(b, omega*omega % p, p)) % p
            a[0] -= value if 2*value <= p else value-p
            native_check(n, p, omega, tuple(a), tuple(b), f'random projection {trial}')
    # This supplied energy-four word tests correction at its projection.
    # It is validation data, never an input-only minimum-discovery claim.
    n, p, omega = 64, 67073, 1266
    word = tuple({1: -1, 4: 1, 24: 1, 42: 1}.get(i, 0) for i in range(n))
    got = native_check(n, p, omega, word[::2], word[1::2], 'supplied short projection')
    assert got.energy == 4


if __name__ == '__main__':
    started = perf_counter()
    small_checks()
    native_checks()
    print(f'PASS all cycle corrections; total seconds={perf_counter()-started:.3f}')
