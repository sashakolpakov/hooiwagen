"""Check balanced integer slope heights and an actual first-shell character variance."""

from collections import Counter
from math import comb, gcd

from native_periodic_cost import integer_ball


def shortest_pair(slope, modulus):
    a, b = (1, slope % modulus), (0, modulus)
    while True:
        qa, qb = sum(v*v for v in a), sum(v*v for v in b)
        if qb < qa:
            a, b, qa = b, a, qb
        dot = a[0]*b[0] + a[1]*b[1]
        if abs(2*dot) <= qa:
            return a, qa
        m = (2*dot + qa) // (2*qa)
        b = (b[0] - m*a[0], b[1] - m*a[1])


def fixture(n, height, t, histogram=False):
    m = t ** (n // 2)
    modulus, slope = m*m + 1, height*(1+m)
    assert t % height == 0 and t-1 > 1 + 2*height**2
    rotated = slope
    best = None
    for _ in range(n):
        (u, v), norm = shortest_pair(rotated, modulus)
        assert (v - rotated*u) % modulus == 0 and 16*norm >= m*m
        best = norm if best is None else min(best, norm)
        rotated = rotated*t % modulus
    u, v = m//height, m-1
    assert gcd(u, v) == 1 and (v-slope*u) % modulus == 0
    assert u*u + v*v <= 2*m*m
    energy = 1 + 2*height*height
    relative_variance_floor = None
    if energy <= 2*n:
        relative_variance_floor = (2**energy*comb(2*n, energy) - 2*n)//(2*n)**2

    if histogram:
        weights = tuple(pow(t, j, modulus) for j in range(n))
        weights += tuple(slope*w % modulus for w in weights)
        counts, native = Counter(), set()
        for word in integer_ball(2*n, energy):
            q = sum(v*v for v in word)
            residue = sum(a*b for a, b in zip(word, weights)) % modulus
            if q == energy:
                counts[residue] += 1
            if q and not residue:
                native.add(word)
        first = tuple(-height if j in (0, n//2) else 0 for j in range(n))
        second = (1,) + (0,)*(n-1)
        expected = set()
        for _ in range(n):
            for sign in (1, -1):
                expected.add(tuple(sign*v for v in first+second))
            first, second = (-first[-1],)+first[:-1], (-second[-1],)+second[:-1]
        assert expected == native and counts[0] == 2*n
        variance = sum(c*c for b, c in counts.items() if b)
        assert variance >= sum(counts.values()) - counts[0]
        print(f"exact ambient shell={sum(counts.values())}, native={counts[0]}, "
              f"variance of a uniform character sum={variance}")
    print(f"n={n}, H={height}, t={t}, Q bits={modulus.bit_length()}, "
          f"minimum={energy}, all {n} rotations passed the height bound, "
          f"least rotation squared norm bits={best.bit_length()}")
    if relative_variance_floor is not None:
        print(f"relative variance lower bound has {relative_variance_floor.bit_length()} bits")


if __name__ == "__main__":
    fixture(4, 2, 12, histogram=True)
    fixture(16, 2, 32)
    fixture(256, 8, 512)
