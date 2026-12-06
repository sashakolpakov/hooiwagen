"""Read native conductor lines from two pairs with independently unknown phases."""

from collections import Counter
from itertools import combinations
from math import gcd

from flint import fmpq_poly, fmpz_mat
from isometric_intersection_fold import line_basis, native_basis, shortest
from rational_control_line_cuts import basis, energy, evaluate
from reciprocal_anchor_origins import anti, determinant, rotate
from rotated_subline_lll import (
    ONE,
    ZERO,
    U,
    field_sqrt,
    interlace,
    projective_roots,
    reciprocal,
    split,
)


def normalize(v, modulus):
    leading = next(x for x in v if x)
    scale = reciprocal(leading, modulus)
    return tuple(x * scale % modulus for x in v)


def key(v):
    return tuple(str(x) for x in v)


def phase_row(g, h, modulus):
    a, b = g
    c, d = h
    inverse = reciprocal(determinant(g, h, modulus), modulus)
    alpha = -(a * d + b * c) * inverse % modulus
    beta = (a * c + U * b * d) * inverse % modulus
    a0, a1 = split(alpha)
    b0, b1 = split(beta)
    return a1, a0, b1, b0


def kernel2(rows, modulus):
    """Null basis of two independent four-column rows."""
    matrix = [list(row) for row in rows]
    pivots = []
    for col in range(4):
        i = len(pivots)
        hit = next((j for j in range(i, 2) if matrix[j][col]), None)
        if hit is None:
            continue
        matrix[i], matrix[hit] = matrix[hit], matrix[i]
        inv = reciprocal(matrix[i][col], modulus)
        row = [inv * x % modulus for x in matrix[i]]
        matrix[i] = row
        j = 1 - i
        multiplier = matrix[j][col]
        matrix[j] = [(x - multiplier * y) % modulus for x, y in zip(matrix[j], row)]
        pivots.append(col)
        if len(pivots) == 2:
            break
    assert len(pivots) == 2
    result = []
    for j in range(4):
        if j not in pivots:
            v = [ZERO] * 4
            v[j] = ONE
            for i, col in enumerate(pivots):
                v[col] = -matrix[i][j]
            result.append(v)
    return result


def quadric(z, modulus):
    a, b, c, d = z
    return (2 * a * b - c * c - U * d * d) % modulus


def read(rows, n):
    e = n // 4
    lower, upper = U**e + 1, U ** (2 * e) + 1
    x, y = kernel2(rows, lower)
    a, c = quadric(x, lower), quadric(y, lower)
    b = (quadric([i + j for i, j in zip(x, y)], lower) - a - c) % lower
    assert any((a, b, c))
    for t in projective_roots(a, b, c, e):
        v = x if t is None else [(t * i + j) % lower for i, j in zip(x, y)]
        u, w = interlace(*v[:2]), interlace(*v[2:])
        norm, odd = split((u * u - U * w * w) % upper)
        assert norm and not odd
        root = field_sqrt(norm, e)
        if root is None:
            continue
        unit = interlace(root)
        f = (u + unit, w) if u + unit or w else (ZERO, ONE)
        yield normalize(f, upper)


def incident(f, g, h, modulus):
    jf = rotate(f, modulus)
    a = determinant(f, g, modulus) * determinant(jf, h, modulus) % modulus
    b = determinant(f, h, modulus) * determinant(jf, g, modulus) % modulus
    assert a or b
    return not anti(a, b, modulus)


def expanded_sources(rows, n, upper, limit):
    """Choose the longer sign of each sum of a row with one of its own rotations."""
    records = {}
    trials = 0
    for w in rows:
        rotated = tuple(w)
        for _ in range(n):
            overlap = sum(a * b for a, b in zip(w, rotated))
            signs = (1, -1) if not overlap else (1 if overlap > 0 else -1,)
            for sign in signs:
                trials += 1
                h = tuple(a + sign * b for a, b in zip(w, rotated))
                cost = energy(h)
                assert cost >= 2 * energy(w)
                v = fmpq_poly(list(h[::2])), fmpq_poly(list(h[1::2]))
                z = normalize(v, upper)
                mate = normalize(rotate(z, upper), upper)
                orbit_key = min(key(z), key(mate))
                candidate = (cost, h)
                if orbit_key not in records or candidate < records[orbit_key][0]:
                    records[orbit_key] = candidate, z if key(z) == orbit_key else mate
            rotated = (-rotated[-1], *rotated[:-1])
    selected = [
        z for _, z in sorted(records.values(), key=lambda entry: entry[0])[:limit]
    ]
    print(
        f"Expanded {len(rows)} longer LLL rows in {trials} trials, "
        f"{len(records)} distinct rotation pairs, retained {len(selected)}"
    )
    return [v for z in selected for v in (z, rotate(z, upper))]


def phase_sizes(f, anchors, lower, upper):
    # Independent check after physical recovery.
    jf = rotate(f, upper)
    counts = Counter()
    for g in anchors:
        a, b = determinant(f, g, upper), determinant(g, jf, upper)
        if not a or not b:
            return None
        counts[key(normalize(split(a * reciprocal(b, upper) % upper), lower))] += 1
    return sorted(counts.values(), reverse=True)


def replay(n, prime, expand):
    omega = next(z for z in range(2, prime) if pow(z, n, prime) == prime - 1)
    lower, upper = U ** (n // 4) + 1, U ** (n // 2) + 1
    original = basis(
        fmpz_mat(native_basis(n, prime, omega)).lll(delta=0.75, eta=0.51, gram="exact")
    )
    incumbent = min(energy(x) for x in original)
    longer = [w for w in original if energy(w) > incumbent]
    if expand:
        source = expanded_sources(longer, n, upper, n + 1)
    else:
        source = []
        for w in longer:
            z = fmpq_poly(list(w[::2])), fmpq_poly(list(w[1::2]))
            source.extend((z, rotate(z, upper)))
    points = {key(normalize(v, upper)): v for v in source}
    anchors = list(points.values())
    pairs, row_bank = {}, {}
    for i, j in combinations(range(len(anchors)), 2):
        row = normalize(phase_row(anchors[i], anchors[j], upper), lower)
        k = key(row)
        pairs.setdefault(k, (i, j))
        row_bank[k] = row
    costs = {}

    def price(f):
        f = normalize(f, upper)
        k = key(f)
        if k not in costs:
            poly = interlace(*f)
            scale = int(poly.denom())
            coords = [int(poly[i] * scale) for i in range(n)]
            content = gcd(*coords)
            lattice = line_basis([z // content for z in coords], prime, omega)
            word = shortest(lattice)
            assert evaluate(word, omega, prime) == 0
            hit = fmpq_poly(list(word[::2])), fmpq_poly(list(word[1::2]))
            assert not determinant(hit, f, upper)
            costs[k] = (energy(word), word)
        return costs[k]

    for f in anchors:
        price(f)
    source_cost = min(c[0] for c in costs.values())
    stats = Counter()
    proposals = {}
    for i, j in combinations(row_bank, 2):
        stats["independent row pairs"] += 1
        for f in read([row_bank[i], row_bank[j]], n):
            stats["normalized phases"] += 1
            for h in (i, j):
                x, y = pairs[h]
                assert incident(f, anchors[x], anchors[y], upper)
            # J mates have the same native price in the coefficient metric.
            mate = normalize(rotate(f, upper), upper)
            fk = min(key(f), key(mate))
            if fk not in proposals:
                proposals[fk] = (
                    price(f),
                    (pairs[i], pairs[j]),
                    len({*pairs[i], *pairs[j]}),
                )
    winner = min((v[0][0] for v in proposals.values()), default=None)
    actual = energy(shortest(original))
    new = [v for fk, v in proposals.items() if v[0][0] == actual and fk not in points]
    print(
        f"n={n}, p={prime}, omega={omega}, LLL={incumbent}, source={source_cost}, true={actual}"
    )
    print(
        f"{len(anchors)} oriented sources, {len(row_bank)} distinct rows, {dict(stats)}, "
        f"{len(proposals)} rotation pairs, {len(costs)} line prices, best={winner}, new ground pairs={len(new)}"
    )
    if new:
        print("Example", new[0])
        audits = []
        for (cost, word), _, _ in new:
            f = fmpq_poly(list(word[::2])), fmpq_poly(list(word[1::2]))
            sizes = phase_sizes(f, anchors, lower, upper)
            assert sizes is not None
            audits.append(sizes)
        print("Largest single phase size per new ground orbit", [s[0] for s in audits])
        if (n, prime, expand) == (16, 47809, True):
            assert min(s[0] for s in audits) == 2
    return incumbent, source_cost, actual, winner, len(new)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degree", type=int, nargs="?", default=16)
    parser.add_argument("prime", type=int, nargs="?", default=47809)
    parser.add_argument(
        "--bare", action="store_true", help="use the longer LLL rows directly"
    )
    args = parser.parse_args()
    summary = replay(args.degree, args.prime, not args.bare)
    if (args.degree, args.prime) == (16, 47809):
        if args.bare:
            assert summary == (9, 9, 8, 9, 0)
        else:
            assert summary[2:4] == (8, 8) and summary[-1] > 0
