"""Exact checks for the two-circle dyadic affine-coset example."""

import argparse
from itertools import combinations, product


def rotate(word, shift):
    m = len(word)
    answer = [0] * m
    for i, value in enumerate(word):
        quotient, j = divmod(i + shift, m)
        answer[j] = -value if quotient % 2 else value
    return tuple(answer)


def conjugate(word):
    return (word[0],) + tuple(-x for x in reversed(word[1:]))


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def norm(word):
    return sum(x * x for x in word)


def multiply(left, right):
    answer = [0] * len(left)
    for i, coefficient in enumerate(left):
        if coefficient:
            for j, entry in enumerate(rotate(right, i)):
                answer[j] += coefficient * entry
    return tuple(answer)


def unit_layers(m):
    a, b, k = 1, 0, 0
    while a * a + 2 * b * b <= m**3:
        a, b = 3 * a + 4 * b, 2 * a + 3 * b
        k += 1
    layers = []
    for sign in (1, -1):
        word = [0] * m
        word[0] = a
        word[m // 4] = sign * b
        word[3 * m // 4] = -sign * b
        layers.append(tuple(word))
    c = norm(layers[0])
    assert c == norm(layers[1]) and m**3 < c <= 34 * m**3
    assert multiply(*layers) == (1,) + (0,) * (m - 1)
    return k, c, layers


def in_coset(word, center, scale):
    step = 2 * scale
    deltas = difference(word, center)
    return all(d % step == 0 for d in deltas) and sum(deltas) // step % 2 == 1


def excluded(m, scale, c, deficit):
    # delta = m*scale - <sign(center),word>. Strict cut breach iff
    # 1+c*delta/(2*scale) < 4^(1/m)*(m-1)/m.
    return (m * (2 * scale + c * deficit))**m < 4 * (2 * scale * (m - 1))**m


def exhaustive_degree(m, center, scale, anchors):
    """Check the complete first shell against every root phase at every anchor."""
    m_ones = (1,) + (0,) * (m - 1)
    phase_exponents = [rotate(m_ones, j) for j in range(2 * m)]
    assert len(set(phase_exponents)) == 2 * m
    max_covered = 0
    num_native = 0
    for signs in product((1, -1), repeat=m):
        word = tuple(a * scale for a in signs)
        if not in_coset(word, center, scale):
            continue
        num_native += 1
        phases = []
        for anchor in anchors:
            v = difference(word, anchor)
            assert any(v)
            vbar = conjugate(v)
            phases.extend(j for j in range(2 * m) if rotate(vbar, j) == v)
        assert len(set(phases)) <= 1
        max_covered = max(max_covered, len(phases))
    assert num_native == 2**(m - 1)
    max_line = 0
    for a, b in combinations(anchors, 2):
        u = difference(b, a)
        ubar = conjugate(u)
        count = 0
        for anchor in anchors:
            v = difference(anchor, a)
            if multiply(ubar, v) == multiply(u, conjugate(v)):
                count += 1
        max_line = max(max_line, count)
    assert max_line == 4
    return num_native, max_covered, max_line


def run(m, exhaust):
    assert m >= 4 and m & (m - 1) == 0
    k, c, layers = unit_layers(m)
    for scale in (1, 50 * m**2 * c):
        center = tuple(scale if i % 3 else -scale for i in range(m))
        cap = m * scale**2
        anchors = [
            tuple(x + 2 * scale * y for x, y in zip(center, rotate(unit, j)))
            for unit in layers for j in range(2 * m)
        ]
        assert len(set(anchors)) == 4 * m
        assert all(in_coset(a, center, scale) and norm(a) > cap for a in anchors)
        assert not in_coset(center, center, scale)
        assert all(norm(difference(a, center)) == 4 * scale**2 * c for a in anchors)
        assert c**m > 4
        assert excluded(m, scale, c, 0)
        assert not excluded(m, scale, c, 2 * scale)
        if scale == 1:
            assert not excluded(m, scale, c, 1)
        else:
            assert excluded(m, scale, c, m)
        print(f"m={m} k={k} C={c} L={scale} anchors={len(anchors)} "
              f"deleted_inward_cube={'yes' if scale > 1 else 'center only'}")
        if exhaust and scale == 1:
            count, covered, largest_line = exhaustive_degree(m, center, scale, anchors)
            print(f"  exact shell={count}, max covered={covered}, "
                  f"distinct-phase recoveries=0, max line={largest_line}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[4, 8, 16, 64, 128])
    parser.add_argument("--exhaust-through", type=int, default=8)
    args = parser.parse_args()
    for degree in args.degrees:
        run(degree, degree <= args.exhaust_through)
