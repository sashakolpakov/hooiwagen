"""Exact small checks of the base ties, repeat bound and inverse selector."""

from collections import Counter
from math import isqrt


def mul(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            k = i+j
            out[k % n] += x*y if k < n else -x*y
    return tuple(out)


def words(n, cap):
    if not n:
        yield ()
        return
    for x in range(-isqrt(cap), isqrt(cap)+1):
        for rest in words(n-1, cap-x*x):
            yield (x,) + rest


def lifts(residues, q, cap):
    if not residues:
        yield ()
        return
    radius = isqrt(cap)
    first = -radius + ((residues[0]+radius) % q)
    for x in range(first, radius+1, q):
        for rest in lifts(residues[1:], q, cap-x*x):
            yield (x,) + rest


def shell(q, h, cap):
    found = {}
    count = 0
    for x in words(len(h), cap):
        count += 1
        ax = sum(i*i for i in x)
        for y in lifts(mul(h, x), q, cap-ax):
            found[x, y] = ax + sum(i*i for i in y)
    del found[((0,)*len(h), (0,)*len(h))]
    return count, found


def orbit(x, y):
    points = set()
    for _ in range(2*len(x)):
        points.add((x, y))
        x = (-x[-1],) + x[:-1]
        y = (-y[-1],) + y[:-1]
    return points


def base(n):
    one, plus, minus = [(1, j) + (0,)*(n-2) for j in (0, 2, -2)]
    _, seen = shell(4, plus, 6)
    expected = set.union(*(orbit(x, y) for x, y in
                           [(one, plus), (one, minus), (plus, one), (minus, one)]))
    assert len(expected) == 8*n and set(seen) == expected and set(seen.values()) == {6}
    return len(seen)


def repeat():
    n = 128
    # Compute (1-X)^(n-n/32) in the binary cyclic ring, independently
    # of the stated geometric-progression formula.
    gen = 1
    for _ in range(n - n//32):
        gen ^= ((gen << 1) & ((1 << n)-1)) | (gen >> (n-1))
    assert gen == sum(1 << i for i in range(0, n, n//32))
    weights = Counter((gen*i).bit_count() for i in range(1, 1 << (n//32)))
    assert min(weights) == 32
    return dict(sorted(weights.items()))


def example():
    q, h = 16, (13, 2, 4, 4)
    count, seen = shell(q, h, 18)
    x, y = (-3, -2, 1, -1), (-1, 0, 1, 1)
    xx, yy = (-1, 0, 1, -1), (1, -2, -3, 1)
    assert count == 1737 and set(seen.values()) == {18}
    assert set(seen) == orbit(x, y) | orbit(xx, yy)
    assert tuple(a-b for a, b in zip(mul(x, yy), mul(y, xx))) == (0, 0, 16, 0)
    F = (0, 1, 1, -3)
    for sign in (-1, 1):
        g = (0, sign, sign, sign)
        assert tuple(i % 2 for i in mul(F, g)) == (1, 0, 0, 0)
        f = tuple(a+b for a, b in zip(mul((1, 2, 0, 0), g), (0, 4, 0, 0)))
        assert all(mul(g, b) != mul(f, a) for a, b in seen)
        defect = tuple(a-b for a, b in zip(f, mul(h, g)))
        v = 0
        while any(i % q for i in defect):
            defect = mul((1, -1, 0, 0), defect)
            v += 1
        assert v == (4 if sign == -1 else 2)
    return count, len(seen)


if __name__ == "__main__":
    print("Full mod-4 grade-six shell at degrees 4,8:", base(4), base(8))
    print("Weights of nonzero words at repetition threshold n=128:", repeat())
    print("n=4, Q=16: first tracks tested and signed grade-18 words:", example())
