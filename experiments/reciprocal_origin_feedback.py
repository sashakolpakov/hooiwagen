"""Try every even/odd ratio output by the failed unit-phase reciprocal selector."""

from collections import Counter
from itertools import combinations

import numpy as np
from conductor_subline_sieve import evaluations
from paired_subline_grade_five import conjugate, hermitian
from reciprocal_anchor_origins import anti, origins
from rotated_subline_lll import projective_roots
from three_anchor_origin_phases import price_all
from two_anchor_subline_renewal import (
    MODULUS,
    M,
    N,
    anchor_pool,
    determinant,
    embed,
    invert,
    rotate,
)


def phase_bank(anchors):
    points = [z for g in anchors for z in (g, rotate(g))]
    source = {}
    for i, j in combinations(range(len(anchors)), 2):
        g = points[2 * i]
        for h in points[2 * j : 2 * j + 2]:
            found = origins(g, h, M)
            if found is None:
                continue
            for z in found:
                for p in (z, rotate(z)):
                    if p[0] and p[1]:
                        c = p[0] * invert(p[1]) % MODULUS
                        source[str(c)] = c
    phases = {}
    for c in source.values():
        phase = c * invert(conjugate(c)) % MODULUS
        opposite = -invert(phase) % MODULUS
        k = min(str(phase), str(opposite))
        phases.setdefault(k, c)
    return points, source, phases


def int_evaluate(poly, root, p):
    v = 0
    for c in reversed(poly):
        v = (v * root + int(c)) % p
    return v


def screen(pair, field, eta, d, m, squares, reads):
    fn, fb = reads
    c = int_evaluate(m, eta, field)
    cb = int_evaluate(m, -eta, field)
    # First column dg and second m Jg. Reduce rows before any products across anchors.
    v = (d * fn[:, 0] % field, d * fn[:, 1] % field)
    V = (d * fb[:, 0] % field, d * fb[:, 1] % field)
    w = (c * eta % field * fn[:, 1] % field, c * fn[:, 0] % field)
    W = (-cb * eta % field * fb[:, 1] % field, cb * fb[:, 0] % field)
    a, b, c, d = [r % field for r in hermitian(v, w, V, W)]
    i, j = pair.T
    q0 = (a[i] * b[j] - b[i] * a[j]) % field
    q1 = (a[i] * d[j] + c[i] * b[j] - d[i] * a[j] - b[i] * c[j]) % field
    q2 = (c[i] * d[j] - d[i] * c[j]) % field
    delta = (q1 * q1 - 4 * q0 * q2) % field
    return pair[squares[delta]]


def exact(v, w, u, x):
    a, b = determinant(u, v), determinant(u, w)
    c, d = determinant(x, v), determinant(x, w)
    q = (
        anti(a, c, MODULUS),
        anti(a, d, MODULUS) + anti(b, c, MODULUS),
        anti(b, d, MODULUS),
    )
    if not any(q):
        assert not determinant(v, u)
        return None

    def check(row, other, z):
        return not anti(determinant(row, z), determinant(other, z), MODULUS)

    roots = []
    for t in projective_roots(*q, M // 2):
        z = (
            v
            if t is None
            else tuple((embed(t) * a + b) % MODULUS for a, b in zip(v, w))
        )
        assert check(v, w, z) and check(u, x, z)
        roots.append(z)
    return roots


def main():
    prime = 70657
    omega = next(x for x in range(2, prime) if pow(x, N, prime) == prime - 1)
    anchors, pure = anchor_pool(prime, omega)
    assert not pure
    points, source, phases = phase_bank(anchors)
    print(
        "nonaxis feedback lines",
        len(source),
        "inequivalent phases",
        len(phases),
        flush=True,
    )
    pairs = np.array(
        [
            (2 * i, 2 * j + o)
            for i, j in combinations(range(len(anchors)), 2)
            for o in (0, 1)
        ],
        dtype=np.int16,
    )
    gauges = []
    for field in (257, 641, 1153):
        root = next(k for k in range(2, field) if pow(k, M, field) == field - 1)
        squares = np.zeros(field, dtype=bool)
        squares[np.arange(field) ** 2 % field] = True
        row = []
        for e in range(1, M, 2):
            eta = pow(root, e, field)
            row.append(
                (
                    field,
                    eta,
                    squares,
                    (evaluations(points, eta, field), evaluations(points, -eta, field)),
                )
            )
        gauges.append(row)
    stats = Counter()
    proposed = {}
    import sys

    repeat = sys.argv[1:] == ["--closure"]

    def canonical(c):
        tag = c * invert(conjugate(c)) % MODULUS
        return min(str(tag), str(-invert(tag) % MODULUS))

    todo = list(phases.items())
    serial = 0
    while serial < len(todo) and serial < 128:
        _, phase = todo[serial]
        d = int(phase.denom())
        m = phase * d
        cs = pairs
        stats["phase pairs"] += len(cs)
        for stage in gauges:
            if d % stage[0][0]:
                for field, eta, squares, reads in stage:
                    cs = screen(cs, field, eta, d % field, m, squares, reads)
            stats["survivors " + str(stage[0][0])] += len(cs)
        lines = [(z, tuple(phase * a % MODULUS for a in rotate(z))) for z in points]
        for i, j in cs:
            roots = exact(*lines[i], *lines[j])
            if roots is None:
                stats["coincident"] += 1
                continue
            stats["exact roots"] += len(roots)
            for z in roots:
                k = None if not z[1] else str(z[0] * invert(z[1]) % MODULUS)
                proposed.setdefault(k, (z, (serial, int(i), int(j))))
                if repeat and z[0] and z[1]:
                    c = z[0] * invert(z[1]) % MODULUS
                    tag = canonical(c)
                    if tag not in phases:
                        phases[tag] = c
                        todo.append((tag, c))
        serial += 1
    print(
        "feedback phases priced",
        serial,
        "queue size",
        len(todo),
        "closure checked",
        repeat,
        flush=True,
    )
    print("charged", dict(stats), "distinct origin lines", len(proposed), flush=True)
    source_count, recovered_count, total = price_all(
        points, proposed, stats, prime, omega
    )
    assert not source_count and not recovered_count
    if repeat:
        assert serial == len(todo) == 17 and len(proposed) == 30 and total == 273
    else:
        assert len(proposed) == 13 and total == 256


if __name__ == "__main__":
    main()
