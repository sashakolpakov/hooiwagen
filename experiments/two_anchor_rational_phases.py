"""Choose the multiplier phase arithmetically from each pair of observed native lines."""

from collections import Counter
from itertools import combinations

from paired_subline_grade_five import conjugate
from three_anchor_origin_phases import price_all
from two_anchor_subline_renewal import (
    MODULUS,
    N,
    anchor_pool,
    determinant,
    invert,
    rotate,
)


def circle(g, h, z):
    """Four lines g,h,z,Jz have real cross ratio, including the endpoints."""
    a = determinant(g, z) * determinant(h, rotate(z)) % MODULUS
    b = determinant(h, z) * determinant(g, rotate(z)) % MODULUS
    return not (a * conjugate(b) - b * conjugate(a)) % MODULUS


def new_origins(g, h, stats):
    if not determinant(g, h):
        stats["coincident centers"] += 1
        return []
    a = determinant(rotate(g), h)
    if not a:
        stats["opposite centers"] += 1
        return []
    b = determinant(rotate(h), h)
    c = determinant(g, rotate(g))
    a2 = a * a % MODULUS
    bc = b * c % MODULUS
    d = a2 * conjugate(a2) % MODULUS
    first = bc * conjugate(a2) % MODULUS
    second = conjugate(first)
    r = first - second
    s = first + second
    if not d + s:
        stats["zero trace"] += 1
        return []
    output = []
    for num, den in ((a * (d - r), 2 * c * d), (b * (d + r), a * (d + s))):
        z = tuple((num * x + den * y) % MODULUS for x, y in zip(g, h))
        assert determinant(g, z) and determinant(h, z)
        assert circle(g, h, z)
        output.append(z)
    assert determinant(*output)
    return output


def main():
    p = 70657
    omega = next(x for x in range(2, p) if pow(x, N, p) == p - 1)
    anchors, pure = anchor_pool(p, omega)
    assert not pure
    points = [z for g in anchors for z in (g, rotate(g))]
    stats = Counter()
    proposed = {}
    for i, j in combinations(range(len(anchors)), 2):
        for rot in (0, 1):
            stats["two-anchor trials"] += 1
            for z in new_origins(anchors[i], points[2 * j + rot], stats):
                stats["exact origins"] += 1
                k = None if not z[1] else str(z[0] * invert(z[1]) % MODULUS)
                proposed.setdefault(k, (z, (i, j, rot)))
    print("input-derived origins", dict(stats), "distinct", len(proposed), flush=True)
    source_count, recovered_count, total = price_all(points, proposed, stats, p, omega)
    assert not source_count and not recovered_count
    assert stats["exact origins"] == 33020 and len(proposed) == 32518 and total == 32774


if __name__ == "__main__":
    main()
