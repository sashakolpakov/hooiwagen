"""List local directions digit by digit from additive generators, then audit small rings."""

from collections import Counter
from itertools import product
from random import Random


def mul(x, y):
    # Unramified quadratic ring with X² = 1-X mod 3, at all precisions.
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c - b * d


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def scaled_add(x, a, y, mod):
    return tuple((u + a * v) % mod for u, v in zip(x, y, strict=True))


def reduce_word(x, mod):
    return tuple(a % mod for a in x)


def inv_mod(x, t):
    m = 3**t
    a, b = x
    scale = pow(a * (a - b) - b * b, -1, m)
    return (scale * (a - b)) % m, (-scale * b) % m


def affine_image(base, columns, mod):
    vals = {reduce_word(base, mod)}
    for col in columns:
        previous = tuple(vals)
        for n in range(1, mod):
            vals.update(scaled_add(w, n, col, mod) for w in previous)
    return vals


def line_key(x):
    a, b = x[:2], x[2:]
    if b == (0, 0):
        return "vertical" if a != (0, 0) else None
    return reduce_word(mul(a, inv_mod(b, 1)), 3)


def directions(base, cols, work):
    lines = {line_key(v) for v in (base, *cols)} - {None}
    if len(lines) <= 1:
        work["line or zero"] += 1
        return lines - {"vertical"}
    vals = affine_image(base, cols, 3)
    all_lines = {line_key(v) for v in vals} - {None}
    finite = all_lines - {"vertical"}
    assert len(vals) <= 1 + (len(finite) + 1) ** 2
    work["enumerated local points"] += len(vals)
    return finite


def digit(word, s, e):
    diff = sub(word[:2], mul(s, word[2:]))
    q = 3**e
    assert all(a % q == 0 for a in diff)
    return reduce_word(tuple(a // q for a in diff) + word[2:], 3)


def restrict(base, cols, s, e, digit_value, mod):
    # Impose two scalar equations mod 3 while retaining every integral preimage.
    def forms(x):
        r = digit(x, s, e)
        return reduce_word(sub(r[:2], mul(digit_value, r[2:])), 3)

    for row in (0, 1):
        coeff = [forms(z)[row] for z in cols]
        p = next((j for j, a in enumerate(coeff) if a), None)
        rhs = -forms(base)[row]
        if p is None:
            if rhs % 3:
                return None
            continue
        h = pow(coeff[p], -1, 3)
        pc = cols[p]
        base = scaled_add(base, (h * rhs) % 3, pc, mod)
        cols = [
            scaled_add(z, (-h * coeff[j]) % 3, pc, mod)
            if j != p
            else tuple(3 * v % mod for v in pc)
            for j, z in enumerate(cols)
        ]
    return base, cols


def list_directions(base, cols, t):
    mod = 3**t
    out = set()
    work = Counter()

    def visit(base, cols, s, e, chart):
        if not any(any(v % 3 for v in w[2:]) for w in (base, *cols)):
            return
        if e == t:
            out.add((chart, s))
            return
        local_base, *local_cols = [digit(z, s, e) for z in (base, *cols)]
        for a in directions(local_base, local_cols, work):
            child = restrict(base, cols, s, e, a, mod)
            assert child is not None
            visit(*child, scaled_add(s, 3**e, a, mod), e + 1, chart)

    visit(base, cols, (0, 0), 0, 0)
    swap = lambda w: w[2:] + w[:2]
    child = restrict(swap(base), [swap(z) for z in cols], (0, 0), 0, (0, 0), mod)
    if child is not None:
        visit(*child, (0, 0), 1, 1)
    return out, work


def direct(points, t):
    out = set()
    for word in points:
        for chart, (a, b) in enumerate(((word[:2], word[2:]), (word[2:], word[:2]))):
            if any(v % 3 for v in b):
                out.add((chart, reduce_word(mul(a, inv_mod(b, t)), 3**t)))
                break
    return out


def audit_progression():
    # Materialized oracle for this test only. A free additive generator and
    # two integer parameters in a symmetric diamond are kept through each prefix.
    mod, t = 9, 2
    zero = (0, 0, 0, 0)
    p, r, h = (1, 0, 1, 1), (0, 2, 1, 0), (3, 5, 2, 7)
    points = {
        scaled_add(scaled_add(scaled_add(zero, i, p, mod), j, r, mod), k, h, mod)
        for i, j in product(range(-3, 4), repeat=2)
        if abs(i) + abs(j) <= 3
        for k in range(mod)
    }
    live = [(points, (0, 0), 0)]
    leaves = set()
    footprints = 0
    while live:
        subset, s, e = live.pop()
        if e == t:
            leaves.add((0, s))
            continue
        local = {digit(v, s, e) for v in subset}
        sums = {scaled_add(a, 1, b, 3) for a in local for b in local}
        assert len(sums) <= 5**2 * len(local)
        counts = Counter(line_key(a) for a in local if a != zero)
        if counts:
            _dominant, num = counts.most_common(1)[0]
            assert (sum(counts.values()) - num) * len(local) <= len(sums) * len(
                counts
            ) * (len(counts) + 1)
        footprints += 1
        for a in counts.keys() - {"vertical"}:
            # Retain the homogeneous prefix itself, including points with
            # nonunit denominator; only emitted ratios require a unit.
            child = {
                v
                for v in subset
                if reduce_word(sub(digit(v, s, e)[:2], mul(a, digit(v, s, e)[2:])), 3)
                == (0, 0)
            }
            live.append((child, scaled_add(s, 3**e, a, mod), e + 1))
    assert leaves == {key for key in direct(points, t) if key[0] == 0}
    print(
        f"symmetric progression audit: {len(points)} keys, {footprints} local footprints, "
        f"{len(leaves)} finite directions"
    )


def main():
    rng = Random(7051)
    zero = (0, 0, 0, 0)
    axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    tests = [
        (zero, []),
        (zero, axes[:2]),
        (zero, axes),
        ((1, 0, 0, 0), [tuple(3 * a for a in w) for w in axes]),
    ]
    tests += [
        (
            tuple(rng.randrange(9) for _ in range(4)),
            [
                tuple(rng.randrange(9) for _ in range(4))
                for _ in range(rng.randrange(4))
            ],
        )
        for _ in range(96)
    ]
    for base, cols in tests:
        proved, _ = list_directions(base, cols, 2)
        assert proved == direct(affine_image(base, cols, 9), 2)
    print(
        f"{len(tests)} complete affine-ring comparisons, including zero and vertical charts"
    )

    t = 40
    mod = 3**t
    s = (1234567890, 987654321)
    base = s + (1, 0)
    cols = [mul(s, v) + v for v in ((3, 0), (0, 3))] + [(0, mod // 3, 0, 0)]
    # Change the generators without identifying the radial and tangent summands.
    cols[0] = scaled_add(cols[0], 665, cols[2], mod)
    cols[1] = scaled_add(cols[1], 92, cols[0], mod)
    base = scaled_add(base, 77, cols[1], mod)
    proved, work = list_directions(base, cols, t)
    expected = {(0, scaled_add(s, a, (0, mod // 3), mod)) for a in range(3)}
    assert proved == expected
    print(
        f"precision {t}, 3^{2 * (t - 1) + 1} absolute keys, {len(proved)} directions, {dict(work)}"
    )
    audit_progression()


if __name__ == "__main__":
    main()
