"""Recover every multiplier phase supported by three lines in the fixed grade-six pool."""

from collections import Counter
from math import comb

import numpy as np
from conductor_subline_sieve import evaluations
from flint import fmpq_poly
from paired_subline_grade_five import build_table, decode, gauges
from reciprocal_anchor_origins import anti
from rotated_subline_lll import projective_roots
from two_anchor_grade_five import orbit, pure_five
from two_anchor_subline_renewal import (
    MODULUS,
    ONE,
    M,
    N,
    Y,
    anchor_pool,
    determinant,
    embed,
    independent_counts,
    invert,
    native,
    polynomial,
    rotate,
    squared,
)


def triples(size):
    arrays = []
    for i in range(size - 2):
        j, k = np.triu_indices(size - i - 1, 1)
        j, k = j + i + 1, k + i + 1
        for oj in (0, 1):
            for ok in (0, 1):
                arrays.append(
                    np.stack((np.full(j.size, 2 * i), 2 * j + oj, 2 * k + ok), axis=1)
                )
    return np.concatenate(arrays).astype(np.int16)


def screen(points, traces, modulus, eta, squares):
    first = evaluations(points, eta, modulus)
    second = evaluations(points, -eta, modulus)

    def determinants(a):
        x, y = a.T
        return (x[:, None] * y - y[:, None] * x) % modulus

    da, db = determinants(first), determinants(second)
    i, j, k = traces.T
    l = (db[k, j] * da[i, k]) % modulus
    r = (da[k, j] * db[i, k]) % modulus
    i0, i1 = first[i].T
    j0, j1 = first[j].T
    b0, b1 = second[i].T
    c0, c1 = second[j].T
    # Matrix [[a,b],[c,d]] carries each first residue reading to its second.
    a = (l * b0 * j1 - r * c0 * i1) % modulus
    b = (-l * b0 * j0 + r * c0 * i0) % modulus
    c = (l * b1 * j1 - r * c1 * i1) % modulus
    d = (-l * b1 * j0 + r * c1 * i0) % modulus
    top = (a * b + eta * c * d) % modulus
    mid = (eta * a * a + b * b + (eta * eta % modulus) * c * c + eta * d * d) % modulus
    discriminant = (mid * mid - 4 * eta * top * top) % modulus
    return traces[squares[discriminant]]


def subline_origins(g, h, k):
    left, right = determinant(k, h), determinant(g, k)
    v = tuple(left * x % MODULUS for x in g)
    w = tuple(right * x % MODULUS for x in h)
    assert determinant(v, w)
    a, b, c = (
        determinant(rotate(v), w),
        determinant(rotate(w), w),
        determinant(v, rotate(v)),
    )
    q = (anti(a, c, MODULUS), anti(b, c, MODULUS), anti(a, b, MODULUS))
    assert any(q)

    def contains(z):
        return not anti(determinant(v, z), determinant(w, z), MODULUS)

    assert contains(k)
    roots = projective_roots(*q, M // 2)
    for t in roots:
        z = (
            v
            if t is None
            else tuple((embed(t) * x + y) % MODULUS for x, y in zip(v, w))
        )
        assert contains(z) and contains(rotate(z))
        yield z


def main():
    prime = 70657
    omega = next(w for w in range(2, prime) if pow(w, N, prime) == prime - 1)
    anchors, lower_pure = anchor_pool(prime, omega)
    assert not lower_pure
    points = [v for g in anchors for v in (g, rotate(g))]
    assert len(anchors) == 129

    def key(z):
        return None if not z[1] else str(z[0] * invert(z[1]) % MODULUS)

    lines = [key(z) for z in points]
    labels = {k: i for i, k in enumerate(sorted(set(lines), key=str))}
    keys = np.array([labels[k] for k in lines])
    traces = triples(len(anchors))
    assert len(traces) == 4 * comb(len(anchors), 3)
    i, j, k = traces.T
    different = (keys[i] != keys[j]) & (keys[i] != keys[k]) & (keys[j] != keys[k])
    print(
        "raw triples",
        len(traces),
        "parallel excluded",
        len(traces) - np.count_nonzero(different),
        flush=True,
    )
    traces = traces[different]
    for q in (257, 641, 1153):
        root = next(k for k in range(2, q) if pow(k, M, q) == q - 1)
        squares = np.zeros(q, dtype=bool)
        squares[np.arange(q) ** 2 % q] = True
        for e in range(1, M, 2):
            traces = screen(points, traces, q, pow(root, e, q), squares)
        print("survivors", q, len(traces), flush=True)
    stats = Counter()
    proposed = {}
    for i, j, k in traces:
        for z in subline_origins(points[i], points[j], points[k]):
            stats["exact roots"] += 1
            zk = key(z)
            proposed.setdefault(zk, (z, (int(i), int(j), int(k))))
    print("field roots", dict(stats), "distinct", len(proposed), flush=True)
    source_count, recovered_count, total_lines = price_all(
        points, proposed, stats, prime, omega
    )
    assert not source_count and not recovered_count
    assert len(traces) == 274 and len(proposed) == 4 and total_lines == 258


def price_all(points, proposed, stats, prime, omega):
    def key(z):
        return None if not z[1] else str(z[0] * invert(z[1]) % MODULUS)

    tables = {}
    results = {}

    def normalize(z):
        return (ONE, fmpq_poly()) if not z[1] else (z[0] * invert(z[1]) % MODULUS, ONE)

    source = {key(g): g for g in points}
    to_price = dict(source)
    to_price.update({k: z for k, (z, t) in proposed.items()})
    assert not pure_five(prime, omega)
    for k, orig in to_price.items():
        a, b = normalize(orig)
        den = int(a.denom())
        for q, eta in gauges():
            if den % q:
                av = int((a * den)(eta)) * pow(den, -1, q) % q
                bv = int(b(eta)) % q
                if av or bv:
                    break
        if (q, eta) not in tables:
            tables[q, eta] = build_table(q, eta)
        table = tables[q, eta]
        lights = [(ONE, 1, 1)] + [
            (ONE + sg * Y**j, (1 + sg * pow(eta, j, q)) % q, 2)
            for j in range(1, M // 2 + 1)
            for sg in (-1, 1)
        ]
        hits = set()
        for side, (lv, hv) in enumerate(((av, bv), (bv, av))):
            if not lv:
                continue
            slope = hv * pow(lv, -1, q) % q
            for light, value, e in lights:
                stats["lookups"] += 1
                recs = table[5 - e].get(value * slope % q, ())
                for rec in [recs] if isinstance(recs, int) else recs:
                    stats["physical trials"] += 1
                    heavy = polynomial(decode(rec, 5 - e))
                    w = (heavy, light) if side else (light, heavy)
                    if native(w, prime, omega) and not determinant(orig, w):
                        assert sum(map(squared, w)) == 5
                        hits.add(orbit(w))
        results[k] = hits
    sourcehits = set().union(*(results[k] for k in source))
    found = set().union(*(results[k] for k in proposed))
    truth = independent_counts(prime, omega)
    print(
        "field and physical costs",
        dict(stats),
        "distinct lines incl source",
        len(results),
        "source orbits",
        len(sourcehits),
        "obtained",
        len(found),
        "ground counts",
        truth,
        flush=True,
    )
    for f in sorted(found):
        triple = next(proposed[k][1] for k in proposed if f in results[k])
        print(
            "orbit",
            tuple((j, c) for j, c in enumerate(f) if c),
            "from chart",
            triple,
            flush=True,
        )

    return len(sourcehits), len(found), len(results)


if __name__ == "__main__":
    main()
