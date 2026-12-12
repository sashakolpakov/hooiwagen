"""Exact tests of strict exposure and forced prime orientation in degree four."""

from collections import Counter
from fractions import Fraction
from itertools import product


def conjugate(x):
    return (x[0], -x[3], -x[2], -x[1])


def multiply(x, y):
    z = [0] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[(i + j) % 4] += a * b if i + j < 4 else -a * b
    return tuple(z)


def value(x):
    h = multiply(x, conjugate(x))
    assert h[2] == 0 and h[3] == -h[1]
    return h[0], h[1]  # h[0] + h[1] sqrt(2)


def rotate(x):
    return (-x[3], *x[:3])


def orientation(x, prime, root):
    return sum(a * pow(root, j, prime) for j, a in enumerate(x)) % prime


def main():
    # The ramified ideal (1-zeta) is the even coordinate-sum lattice D4.
    words = [v for v in product(range(-1, 2), repeat=4)
             if sum(v) % 2 == 0 and sum(a * a for a in v) == 2]
    profiles = Counter(value(v) for v in words)
    assert profiles == {(2, -1): 8, (2, 0): 8, (2, 1): 8}
    # Normalizing at h=2 sets b0=1/2. The two opposite profiles force b1=0.
    assert tuple(sum(pair) for pair in zip((2, -1), (2, 1))) == (4, 0)
    # The unnormalized weight 1-sqrt(2)/8 exposes 2+sqrt(2).
    # Every longer D4 word costs at least 4*(1-2/8)=3.
    costs = {h: h[0] - Fraction(h[1], 4) for h in profiles}
    assert costs[2, 1] == min(costs.values()) == Fraction(7, 4)
    assert [h for h, cost in costs.items() if cost == min(costs.values())] == [(2, 1)]
    print(f"D4 shell={len(words)} profiles={sorted(profiles.items())} exposed_cost={min(costs.values())}")

    generator = (2, -1, 0, 0)
    h = value(generator)
    assert h == (5, -2) and h[0] ** 2 - 2 * h[1] ** 2 == 17 > 4 ** 2
    # Integral words with this value have ordinary squared length five.
    representatives = {v for v in product(range(-2, 3), repeat=4) if value(v) == h}
    orbits = []
    for u in (generator, conjugate(generator)):
        orbit = set()
        for _ in range(8):
            orbit.add(u)
            u = rotate(u)
        orbits.append(orbit)
    assert orbits[0].isdisjoint(orbits[1])
    assert representatives == orbits[0] | orbits[1] and len(representatives) == 16
    for u in orbits[0]:
        assert orientation(u, 17, 2) == 0 and orientation(u, 17, 9) != 0
    for u in orbits[1]:
        assert orientation(u, 17, 2) != 0 and orientation(u, 17, 9) == 0
    print("norm=17 threshold=16 integral_words=16 words_in_each_oriented_ideal=8")


if __name__ == "__main__":
    main()
