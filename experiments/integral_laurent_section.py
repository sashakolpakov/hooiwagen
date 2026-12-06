"""Compare a native isolated-score coefficient lattice with its rational span.

The main ternary evaluation is one digit transfer in an unramified ring
modulo nine. Exact coefficient matrices from an independent physical shell
enumeration audit the identity and provide the rational comparison. The
displayed native arm was selected in a finite search on two existing inputs.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import isqrt
from random import Random

import numpy as np
from flint import fmpq_mat, fmpz_mat, fq_default_ctx, nmod_mat, nmod_poly


N, P, ROOT, E, M, SCORE, C = 8, 353, 304, 6, 6, -11, 0
rng = Random(9)
WEIGHTS = tuple(rng.randint(-4, 4) for _ in range(N))
RAW = tuple((pow(ROOT, j, P) + P // 2) % P - P // 2 for j in range(N))


def ident(n):
    return fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])


def stack(a, b):
    return fmpz_mat(a.tolist() + b.tolist())


def beside(a, b):
    return fmpz_mat([x + y for x, y in zip(a.tolist(), b.tolist())])


def basis(a):
    rows = [row for row in a.hnf().tolist() if any(row)]
    return fmpz_mat(rows) if rows else fmpz_mat(0, a.ncols())


def kernel(a):
    h, u = a.hnf(transform=True)
    rows = [row for image, row in zip(h.tolist(), u.tolist()) if not any(image)]
    return fmpz_mat(rows) if rows else fmpz_mat(0, a.nrows())


def saturated(a):
    return basis(kernel(kernel(a.transpose()).transpose()))


def invariants(a):
    h = basis(a).snf()
    return [int(h[i, i]) for i in range(h.nrows())]


def data_matrices(matrix, coords, forms):
    # Column order: target monomial, unmarked H, physical H_i, prior G.
    rows = matrix.tolist()
    d = fmpz_mat([row[2:2 + coords] for row in rows])
    w = fmpz_mat([row[:2] + row[2 + coords:] for row in rows])
    b = [1, 1] + [0] * (w.ncols() - 2)
    if forms:
        w = beside(w, d * fmpz_mat([v for v, _ in forms]).transpose())
        b += [v for _, v in forms]
    return w, b, d


def modular_image(w, b, d, modulus):
    """Find all x=kD subject to kW=b over Z/modulus, including zero divisors."""
    h, u = stack(w, -modulus * ident(w.ncols())).hnf(transform=True)
    htop = fmpz_mat(h.tolist()[:w.ncols()])
    top = fmpz_mat(u.tolist()[:w.ncols()])
    lift = fmpq_mat([b]) * fmpq_mat(htop).inv()
    assert all(y.denominator == 1 for y in lift.tolist()[0])
    coefficients = (fmpz_mat([[int(y) for y in lift.tolist()[0]]]) * top).tolist()[0]
    rep = (fmpz_mat([coefficients[:d.nrows()]]) * d).tolist()[0]
    left = fmpz_mat([row[:d.nrows()] for row in u.tolist()[w.ncols():]])
    directions = basis(stack(left * d, modulus * ident(d.ncols())))
    return [int(y) % modulus for y in rep], directions


def relative_index(ambient, directions):
    # Coefficients of ambient rows whose sum lies in directions.
    n = ambient.nrows()
    k = kernel(stack(ambient, -directions))
    preimage = basis(fmpz_mat([row[:n] for row in k.tolist()]))
    return abs(int(preimage.det()))


class Unramified:
    def __init__(self, q, precision, degree):
        self.degree = degree
        self.modulus = q ** precision
        coeff = fq_default_ctx(q, degree, 'z').modulus()
        self.polynomial = nmod_poly([int(x) for x in coeff], self.modulus)
        root = nmod_poly([0, 1], self.modulus)
        # Teichmuller lift from F_{q^degree}. Its residue has full field degree.
        self.order_bound = q ** degree - 1
        self.alpha = pow(root, q ** (degree * (precision - 1)), self.polynomial)
        assert pow(self.alpha, self.order_bound, self.polynomial) == 1

    @cache
    def power(self, exponent):
        v = pow(self.alpha, exponent % self.order_bound, self.polynomial)
        return self.vector(v)

    def vector(self, polynomial):
        coeff = [int(x) for x in polynomial]
        return np.array(coeff + [0] * (self.degree - len(coeff)), dtype=np.int64)

    @cache
    def multiplication(self, exponent):
        v = nmod_poly(self.power(exponent).tolist(), self.modulus)
        z = nmod_poly([0, 1], self.modulus)
        rows = []
        for _ in range(self.degree):
            rows.append(self.vector(v))
            v = v * z % self.polynomial
        return np.array(rows)


    def multiply(self, v, exponent):
        return v @ self.multiplication(exponent)


class Grid:
    """Small-diameter independent integer recovery at a grid of prime-field points."""
    modulus = 65537

    def __init__(self):
        h = isqrt(E * sum(a*a for a in RAW))
        self.exponents = range((-h) // M, h // M + 1)
        self.degree = len(self.exponents)

    @cache
    def power(self, k):
        return np.array([pow(z, k, self.modulus) for z in range(1, self.degree + 1)],
                        dtype=np.int64)

    def multiply(self, v, exponent):
        return v * self.power(exponent)


def native_evaluation(ring, trit=None):
    form, rhs = trit if trit is not None else ([0] * N, 0)
    last = max((i for i, a in enumerate(form) if a), default=-1)
    one = np.zeros((N + 1, ring.degree), dtype=np.int64)
    one[0] = ring.power(0)
    part = {(0, 0, 0, 0): one}
    work = Counter()
    for i, (h, w) in enumerate(zip(RAW, WEIGHTS)):
        new = {}
        tail = sum(y*y for y in WEIGHTS[i + 1:])
        for (e, s, r, g), payload in part.items():
            bound = isqrt(E - e)
            for x in range(-bound, bound + 1):
                e2, s2 = e + x*x, s + w*x
                if s2 - isqrt((E - e2) * tail) > SCORE:
                    continue
                k, r2 = divmod(r + h*x, M)
                g2 = (g + form[i] * x) % 3
                if i >= last and g2 != rhs:
                    continue
                key = (e2, s2, r2, g2)
                v = ring.multiply(payload, k)
                v[i + 1] += x * v[0]
                if key in new:
                    new[key] += v
                else:
                    new[key] = v
                work["digit transitions"] += 1
        for v in new.values():
            v %= ring.modulus
        part = new
        work["layer states"] += len(part)
    grades = sorted(s for e, s, r, g in part if e == E and r == C % M and g == rhs)
    columns = [ring.power(C // M), *part[E, SCORE, C % M, rhs]]
    for s in grades:
        if s < SCORE:
            columns.extend(part[E, s, C % M, rhs])
    return fmpz_mat(np.array(columns).T.tolist()), grades, dict(work)


def shell(n, e):
    if n == 0:
        if e == 0:
            yield ()
        return
    for v in range(-isqrt(e), isqrt(e) + 1):
        for tail in shell(n - 1, e - v*v):
            yield (v,) + tail


def exact_audit(grades):
    raw = defaultdict(lambda: defaultdict(lambda: [0] * (N + 1)))
    native, universe = [], 0
    for x in shell(N, E):
        universe += 1
        s = sum(t*y for t, y in zip(x, WEIGHTS))
        v = sum(t*y for t, y in zip(x, RAW))
        if v % P == 0:
            native.append((s, x))
        if s <= SCORE and v % M == C % M:
            out = raw[s][v // M]
            for i, value in enumerate((1, *x)):
                out[i] += value
    least = min(s for s, _ in native)
    winners = [x for s, x in native if s == least]
    assert least == SCORE and len(winners) == 1
    exponents = sorted(set.union({C // M}, *(set(raw[s]) for s in grades)))
    cols = []
    for v in exponents:
        row = [int(v == C // M)]
        for s in [SCORE] + [s for s in grades if s < SCORE]:
            row.extend(raw[s][v])
        cols.append(row)
    return fmpz_mat(cols), exponents, universe, native, winners[0]


def native():
    ring = Unramified(3, 2, 32)
    measured, grades, work = native_evaluation(ring)
    actual, exponents, total, native_words, f = exact_audit(grades)
    evaluate = fmpz_mat([ring.power(i).tolist() for i in exponents]).transpose()
    difference = evaluate * actual - measured
    assert all(int(x) % 9 == 0 for row in difference.tolist() for x in row)
    rank = nmod_mat([[int(x) for x in row] for row in evaluate.tolist()], 3).rank()
    assert rank == len(exponents)  # Full column rank mod 3 also over Z/9.
    forms = [(WEIGHTS, SCORE), (RAW, C)]
    w, b, d = data_matrices(actual, N, forms)
    true_lattice = basis(kernel(w) * d)
    rational_section = saturated(true_lattice)
    assert invariants(true_lattice) == [1, 1, 3]
    assert relative_index(rational_section, true_lattice) == 3
    w2, b2, d2 = data_matrices(measured, N, forms)
    test = fmpz_mat([[1, 1, 0, 0, 0, 0, 0, 0]]).transpose()
    assert any(int(r[0]) % 3 for r in (rational_section * test).tolist())
    selected = None
    for modulus in (3, 9):
        rep, directions = modular_image(w2, b2, d2, modulus)
        assert relative_index(rational_section, directions) == 3
        fixed = all(int(r[0]) % 3 == 0 for r in (directions * test).tolist())
        assert fixed == (modulus == 9)
        if fixed:
            acquired, further = [], []
            for weight in (1, 2):
                for sites in combinations(range(N), weight):
                    for signs in product((1, -1), repeat=weight - 1):
                        a = [0] * N
                        for site, sign in zip(sites, (1, *signs)):
                            a[site] = sign
                        form = fmpz_mat([a]).transpose()
                        forced = not any(int(r[0]) % 3 for r in
                                         (directions * form).tolist())
                        fresh = any(int(r[0]) % 3 for r in
                                    (rational_section * form).tolist())
                        if forced:
                            rhs = sum(y*z for y, z in zip(rep, a)) % 3
                            acquired.append((a, rhs))
                            if fresh:
                                further.append((a, rhs))
            selected = acquired[0]
            assert selected == ([1, 1, 0, 0, 0, 0, 0, 0], 0) and selected in further
            assert all(sum(y*z for y, z in zip(f, a)) % 3 == rhs
                       for a, rhs in acquired)
            print(f"blind short-row scan: {len(acquired)} forced, {len(further)} further trit rows; "
                  f"first is {acquired[0]}")
        print(f"native modulus {modulus}: rational section index 3, "
              f"x0+x1 fixed mod 3 by modular data alone: {fixed}")
    print(f"rational direction rank {rational_section.nrows()}, "
          f"integral Smith factors {invariants(true_lattice)}, "
          f"field degree {ring.degree}, {len(exponents)} attained exponents, "
          f"{actual.ncols()} columns, {work}")
    # For a physical retransfer only the small raw remainder is stored;
    # the exact raw target is enforced at coefficient extraction.
    w0, _, d0 = data_matrices(actual, N, [(WEIGHTS, SCORE)])
    normals = kernel((kernel(w0) * d0).transpose())
    survivors = Counter()
    for x in shell(N, E):
        if sum(a*y for a, y in zip(WEIGHTS, x)) != SCORE:
            continue
        if (sum(a*y for a, y in zip(RAW, x)) - C) % M:
            continue
        survivors["small residue"] += 1
        diff = fmpz_mat([[a-b for a, b in zip(x, f)]])
        if any((diff * normals.transpose()).tolist()[0]):
            continue
        survivors["rational cut"] += 1
        if (x[0] + x[1]) % 3 == 0:
            survivors["extra trit"] += 1
    assert list(survivors.values()) == [8, 6, 3]
    print(f"audited actual retransfer records: {dict(survivors)}")
    print(f"grade {E} audit: {total} ambient words, {len(native_words)} native, "
          f"unique least score {SCORE} at {f}; supplied arm, modulus and seed")



    return selected


def terminal(cut):
    assert cut is not None
    grid = Grid()
    values, _, work = native_evaluation(grid, trit=cut)
    p = grid.modulus
    matrix = nmod_mat([grid.power(i).tolist() for i in grid.exponents], p).transpose()
    measurements = nmod_mat([[int(v) for v in row] for row in values.tolist()], p)
    decoded = matrix.inv() * measurements
    # Additive energy DP upper-bounds entries even on all foreign discrepancies.
    totals = [1] + [0] * E
    for _ in range(N):
        totals = [sum(totals[e - x*x] for x in range(-isqrt(e), isqrt(e) + 1))
                  for e in range(E + 1)]
    assert 2 * totals[E] * isqrt(E) < p
    a = fmpz_mat([[(int(v) + p // 2) % p - p // 2 for v in row]
                  for row in decoded.tolist()])
    w, b, d = data_matrices(a, N, [(WEIGHTS, SCORE), (RAW, C)])
    h, u = w.hnf(transform=True)
    rank = h.rank()
    top = fmpz_mat(h.tolist()[:rank])
    cols = [next(j for j, v in enumerate(row) if v) for row in top.tolist()]
    sub = fmpq_mat([[row[j] for j in cols] for row in top.tolist()])
    co = fmpq_mat([[b[j] for j in cols]]) * sub.inv()
    assert all(v.denominator == 1 for v in co.tolist()[0])
    co = fmpz_mat([[int(v) for v in co.tolist()[0]]])
    assert co * top == fmpz_mat([b])
    origin = [int(v) for v in (co * fmpz_mat(u.tolist()[:rank]) * d).tolist()[0]]
    line = basis(kernel(w) * d)
    assert invariants(line) == [2]
    v = [int(y) for y in line.tolist()[0]]
    nearest = -sum(a*y for a, y in zip(origin, v)) // sum(y*y for y in v)
    hits = []
    for k in [nearest, nearest + 1]:
        x = tuple(a+k*y for a, y in zip(origin, v))
        if (sum(y*y for y in x) == E
                and sum(a*y for a, y in zip(WEIGHTS, x)) == SCORE
                and sum(a*y for a, y in zip(RAW, x)) == C
                and sum(a*y for a, y in zip(cut[0], x)) % 3 == cut[1]):
            hits.append(x)
    assert len(hits) == 1
    print(f"retransfer after the single acquired trit: {grid.degree} grid points, "
          f"{work}, integer direction rank 1 (Smith 2); two nearest integers give {hits[0]}")
    return hits[0]


def synthetic():
    # At exponents 0,1,2,3 the columns are 1, H0=1+X+X²+X³, H1=1+X,
    # and an earlier, unmarked G=3X+27X². Unknown target digit is the
    # constant coefficient of H1. This is an algebraic control.
    actual = fmpz_mat([[1, 1, 1, 0], [0, 1, 1, 3],
                       [0, 1, 0, 27], [0, 1, 0, 0]])
    w, _, d = data_matrices(actual, 1, [])
    integral = basis(kernel(w) * d)
    assert invariants(integral) == [9] and saturated(integral) == ident(1)
    for precision, expected in [(1, 1), (2, 3), (3, 9)]:
        ring = Unramified(3, precision, 5)
        ev = fmpz_mat([ring.power(i).tolist() for i in range(4)]).transpose()
        assert nmod_mat([[int(x) for x in r] for r in ev.tolist()], 3).rank() == 4
        w, b, d = data_matrices(ev * actual, 1, [])
        rep, lattice = modular_image(w, b, d, ring.modulus)
        assert lattice[0, 0] == expected and (rep[0] - 1) % expected == 0
        print(f"synthetic modulus {ring.modulus}: x = 1 mod {expected}")


if __name__ == "__main__":
    terminal(native())
    synthetic()
