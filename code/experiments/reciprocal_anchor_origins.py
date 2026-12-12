"""Recover common origins of two input anchors at one conductor step."""

from collections import Counter
from itertools import combinations
from math import gcd

from flint import fmpq_poly, fmpz_mat
from isometric_intersection_fold import line_basis, native_basis, shortest
from rational_control_line_cuts import basis, energy, evaluate
from rotated_subline_lll import U, interlace, projective_roots, reciprocal, split

PANEL = {
    8: (17, 97, 113, 241, 337, 577, 881, 3217),
    16: (257, 577, 1153, 4993, 47809, 99713, 65537),
}


def rotate(v, modulus):
    return U * v[1] % modulus, v[0]


def determinant(u, v, modulus):
    return (u[0] * v[1] - u[1] * v[0]) % modulus


def anti(a, b, modulus):
    def conjugate(poly):
        return fmpq_poly([(-1) ** j * x for j, x in enumerate(poly)])

    even, odd = split((a * conjugate(b) - conjugate(a) * b) % modulus)
    assert not even
    return odd


def origins(g, h, lower_degree):
    """None is a coincident pair. Lists contain all isolated projective intersections."""
    modulus = U**lower_degree + 1
    w, v = rotate(g, modulus), rotate(h, modulus)
    a, b = (determinant(h, x, modulus) for x in (g, w))
    c, d = (determinant(v, x, modulus) for x in (g, w))
    quadratic = (
        anti(a, c, modulus),
        anti(a, d, modulus) + anti(b, c, modulus),
        anti(b, d, modulus),
    )
    if not any(quadratic):
        # Equality of C_g and C_h forces equality of their center F-lines.
        assert not determinant(g, h, modulus)
        return None
    output = []
    for t in projective_roots(*quadratic, lower_degree // 2):
        z = (
            g
            if t is None
            else tuple((interlace(t) * x + y) % modulus for x, y in zip(g, w))
        )
        # Check both incidences over F, including the recovered origin's reverse incidence.
        for row, rotated in ((g, w), (h, v)):
            assert not anti(
                determinant(row, z, modulus), determinant(rotated, z, modulus), modulus
            )
            assert not anti(
                determinant(z, row, modulus),
                determinant(rotate(z, modulus), row, modulus),
                modulus,
            )
        output.append(z)
    return output


def replay(n, prime):
    omega = next(x for x in range(2, prime) if pow(x, n, prime) == prime - 1)
    degree, modulus = n // 2, U ** (n // 2) + 1
    native = native_basis(n, prime, omega)
    rows = basis(fmpz_mat(native).lll(delta=0.75, eta=0.51, gram="exact"))
    cap = min(map(energy, rows))
    anchors = [
        (i, (fmpq_poly(list(w[::2])), fmpq_poly(list(w[1::2]))))
        for i, w in enumerate(rows)
        if energy(w) > cap
    ]

    def key(z):
        return None if not z[1] else str(z[0] * reciprocal(z[1], modulus) % modulus)

    costs = {}

    def price(z):
        k = key(z)
        if k not in costs:
            polynomial = interlace(*z)
            den = int(polynomial.denom())
            coordinates = [int(polynomial[i] * den) for i in range(n)]
            content = gcd(*coordinates)
            word = tuple(
                shortest(line_basis([a // content for a in coordinates], prime, omega))
            )
            physical = (fmpq_poly(list(word[::2])), fmpq_poly(list(word[1::2])))
            assert not evaluate(word, omega, prime) and not determinant(
                z, physical, modulus
            )
            costs[k] = word
        return k

    source = {price(z) for _, g in anchors for z in (g, rotate(g, modulus))}
    stats = Counter()
    obtained = {}
    for (i, a), (j, b) in combinations(anchors, 2):
        for ir, g in enumerate((a, rotate(a, modulus))):
            for jr, h in enumerate((b, rotate(b, modulus))):
                stats["pairs"] += 1
                found = origins(g, h, degree)
                if found is None:
                    stats["coincident"] += 1
                    continue
                stats["finite roots"] += len(found)
                for z in found:
                    k = price(z)
                    obtained.setdefault(k, (i, ir, j, jr))
    selector_prices = len(costs)
    baseline = []
    if (n, prime) == (16, 47809):
        # Compare the older S(v,w) intersected with J S(v,w) on ALL LLL rows.
        controls = [(fmpq_poly(list(x[::2])), fmpq_poly(list(x[1::2]))) for x in rows]
        for v, h in combinations(controls, 2):
            w = h
            for rotation in range(4):
                if rotation:
                    w = rotate(w, modulus)
                if not determinant(v, w, modulus):
                    continue
                a = determinant(rotate(v, modulus), w, modulus)
                b = determinant(rotate(w, modulus), w, modulus)
                c = determinant(v, rotate(v, modulus), modulus)
                roots = projective_roots(
                    anti(a, c, modulus),
                    anti(b, c, modulus),
                    anti(a, b, modulus),
                    degree // 2,
                )
                for t in roots:
                    z = (
                        v
                        if t is None
                        else tuple(
                            (interlace(t) * x + y) % modulus for x, y in zip(v, w)
                        )
                    )
                    baseline.append(price(z))
    # Only now audit against the minimum in the unrestricted native lattice.
    mu = energy(shortest(rows))
    winners = {k for k in obtained if energy(costs[k]) == mu}
    new = winners - source
    example = next(((obtained[k], costs[k]) for k in obtained if k in new), None)
    print(
        f"{n} {prime} {omega} {cap} {mu} {len(anchors)} {stats['pairs']} "
        f"{stats['coincident']} {stats['finite roots']} {len(obtained)} {selector_prices} "
        f"{len(winners)} {len(new)} {example}"
    )
    if (n, prime) == (16, 47809):
        assert cap == 9 and mu == 8 and len(winners) == len(new) == 2
        hit = next(k for k in obtained if obtained[k] == (3, 0, 7, 0) and k in winners)
        word = costs[hit]
        f = fmpq_poly(list(word[::2])), fmpq_poly(list(word[1::2]))
        for j, parameter in ((3, 1 + U**2), (7, U**2)):
            g = fmpq_poly(list(rows[j][::2])), fmpq_poly(list(rows[j][1::2]))
            lift = tuple(
                (a + parameter * b) % modulus for a, b in zip(f, rotate(f, modulus))
            )
            assert not determinant(g, lift, modulus)
    if baseline:
        baseline_best = min(energy(costs[k]) for k in baseline)
        simple_word = tuple(a - b for a, b in zip(rows[2], rows[15]))
        assert evaluate(simple_word, omega, prime) == 0 and energy(simple_word) == mu
        assert mu < baseline_best
        print(
            f"p=47809 older rotation test: 480 trials, {len(baseline)} roots, "
            f"{len(set(baseline))} distinct lines, minimum recovered={baseline_best}; "
            f"direct row difference cost={energy(simple_word)}"
        )


def degree64():
    from paired_subline_grade_five import build_table, decode, gauges
    from two_anchor_grade_five import orbit, pure_five
    from two_anchor_subline_renewal import (
        MODULUS,
        ONE,
        M,
        N,
        Y,
        anchor_pool,
        independent_counts,
        native,
        polynomial,
        squared,
    )

    prime = 70657
    omega = next(r for r in range(2, prime) if pow(r, N, prime) == prime - 1)
    anchors, lower_pure = anchor_pool(prime, omega)
    assert not lower_pure
    source = {}

    def normalized(z):
        if not z[1]:
            return (ONE, fmpq_poly())
        return (z[0] * reciprocal(z[1], MODULUS) % MODULUS, ONE)

    for g in anchors:
        for z in (g, rotate(g, MODULUS)):
            a, b = normalized(z)
            source[str(a), str(b)] = (a, b)
    lines = {}
    statistics = Counter()
    for (i, v), (j, w) in combinations(enumerate(anchors), 2):
        for ir, g in enumerate((v, rotate(v, MODULUS))):
            for jr, h in enumerate((w, rotate(w, MODULUS))):
                statistics["pairs"] += 1
                found = origins(g, h, M)
                if found is None:
                    statistics["coincident"] += 1
                    continue
                statistics["finite roots"] += len(found)
                for z in found:
                    a, b = normalized(z)
                    lines.setdefault((str(a), str(b)), ((a, b), (i, ir, j, jr)))

    # Exact lines are acquired before any physical half-word table is scanned.
    pure = pure_five(prime, omega)
    assert not pure
    tables = {}

    def price_line(z):
        a, b = z
        hits = set()
        den = int(a.denom())
        for field, eta in gauges():
            if den % field:
                av = int((a * den)(eta)) * pow(den, -1, field) % field
                bv = int(b(eta)) % field
                if av or bv:
                    break
        if (field, eta) not in tables:
            tables[field, eta] = build_table(field, eta)
        table = tables[field, eta]
        lights = [(ONE, 1, 1)] + [
            (ONE + sg * Y**j, (1 + sg * pow(eta, j, field)) % field, 2)
            for j in range(1, M // 2 + 1)
            for sg in (-1, 1)
        ]
        for side, (lv, hv) in enumerate(((av, bv), (bv, av))):
            if not lv:
                continue
            ratio = hv * pow(lv, -1, field) % field
            for light, value, grade in lights:
                statistics["physical lookups"] += 1
                assert value
                recs = table[5 - grade].get(ratio * value % field, ())
                for r in [recs] if isinstance(recs, int) else recs:
                    heavy = polynomial(decode(r, 5 - grade))
                    word = (heavy, light) if side else (light, heavy)
                    statistics["exact physical trials"] += 1
                    if native(word, prime, omega) and not determinant(z, word, MODULUS):
                        assert sum(map(squared, word)) == 5
                        hits.add(orbit(word))
        return hits

    all_lines = dict(source)
    all_lines.update({k: v[0] for k, v in lines.items()})
    results = {k: price_line(z) for k, z in all_lines.items()}
    returned = set().union(*(results[k] for k in lines))
    source_hits = set().union(*(results[k] for k in source))
    # Independent full original grade enumeration runs last.
    counts = independent_counts(prime, omega)
    assert counts[:4] == [0] * 4 and counts[4]
    assert len(anchors) == 129 and len(lines) == 34
    assert counts == [0, 0, 0, 0, 2688] and not returned and not source_hits
    print(f"n=64 p={prime} omega={omega} anchors={len(anchors)} {dict(statistics)}")
    print(
        f"exact candidate lines={len(lines)} total lines checked={len(all_lines)} "
        f"heavy tables={len(tables)} winning pairs of indexes shown as i,ir,j,jr"
    )
    print(
        f"original grade counts={counts} source orbits={len(source_hits)} "
        f"recovered orbits={len(returned)} new orbits={len(returned - source_hits)}"
    )
    for k in lines:
        for word in sorted(results[k] - source_hits):
            print(lines[k][1], tuple((i, v) for i, v in enumerate(word) if v))


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--degree64"]:
        degree64()
        sys.exit()
    print(
        "n p omega cap mu anchors pairs coincident roots recovered_lines total_SVP winning new example"
    )
    for degree, primes in PANEL.items():
        for prime in primes:
            replay(degree, prime)
