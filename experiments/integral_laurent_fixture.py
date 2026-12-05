"""Shared arithmetic and physical audit for the selected Laurent score fixture."""

from collections import Counter, defaultdict
from math import isqrt
from random import Random

import numpy as np
from flint import fmpq_mat, fmpz_mat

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
    d = fmpz_mat([row[2 : 2 + coords] for row in rows])
    w = fmpz_mat([row[:2] + row[2 + coords :] for row in rows])
    b = [1, 1] + [0] * (w.ncols() - 2)
    if forms:
        w = beside(w, d * fmpz_mat([v for v, _ in forms]).transpose())
        b += [v for _, v in forms]
    return w, b, d


def modular_image(w, b, d, modulus):
    """Find all x=kD subject to kW=b over Z/modulus, including zero divisors."""
    h, u = stack(w, -modulus * ident(w.ncols())).hnf(transform=True)
    htop = fmpz_mat(h.tolist()[: w.ncols()])
    top = fmpz_mat(u.tolist()[: w.ncols()])
    lift = fmpq_mat([b]) * fmpq_mat(htop).inv()
    assert all(y.denominator == 1 for y in lift.tolist()[0])
    coefficients = (fmpz_mat([[int(y) for y in lift.tolist()[0]]]) * top).tolist()[0]
    rep = (fmpz_mat([coefficients[: d.nrows()]]) * d).tolist()[0]
    left = fmpz_mat([row[: d.nrows()] for row in u.tolist()[w.ncols() :]])
    directions = basis(stack(left * d, modulus * ident(d.ncols())))
    return [int(y) % modulus for y in rep], directions


def native_evaluation(ring, trit=None):
    form, rhs = trit if trit is not None else ([0] * N, 0)
    last = max((i for i, a in enumerate(form) if a), default=-1)
    one = np.zeros((N + 1, ring.degree), dtype=np.int64)
    one[0] = ring.power(0)
    part = {(0, 0, 0, 0): one}
    work = Counter()
    for i, (h, w) in enumerate(zip(RAW, WEIGHTS)):
        new = {}
        tail = sum(y * y for y in WEIGHTS[i + 1 :])
        for (e, s, r, g), payload in part.items():
            bound = isqrt(E - e)
            for x in range(-bound, bound + 1):
                e2, s2 = e + x * x, s + w * x
                if s2 - isqrt((E - e2) * tail) > SCORE:
                    continue
                k, r2 = divmod(r + h * x, M)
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
        for tail in shell(n - 1, e - v * v):
            yield (v,) + tail


def exact_audit(grades):
    raw = defaultdict(lambda: defaultdict(lambda: [0] * (N + 1)))
    native, universe = [], 0
    for x in shell(N, E):
        universe += 1
        s = sum(t * y for t, y in zip(x, WEIGHTS))
        v = sum(t * y for t, y in zip(x, RAW))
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
