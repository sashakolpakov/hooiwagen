"""Exact local counts for two marked even-unimodular Hecke neighbors.

FRACTIONAL_ROOT_CUTOFF_SIX.md proves the reduction to these local checks.
This replay does not construct the 4096-dimensional Grams or run quantum
recognition. The independent binary distance certificate is in
hidden_frame_distance.cpp.
"""

from math import isqrt


def main():
    n = 2048
    p = 65537
    assert all(p % k for k in range(2, isqrt(p) + 1))
    omega = pow(3, (p - 1) // (2 * n), p)
    assert pow(omega, n, p) == p - 1
    powers = {pow(omega, j, p): j for j in range(2 * n)}
    assert len(powers) == 2 * n
    assert p ** 96 < 2**n

    seed = "2100221320203021113312331223303203103331310210102323212212101133"
    stride = n // len(seed)
    old_support = {stride * k for k, a in enumerate(seed) if int(a) % 2}
    period = 8
    stripes = {k for k in range(n) if k % period in (1, period - 1)}
    assert stride % period == 0
    assert len(old_support) == 35 and n // period > 12 + 6 * len(old_support)
    new_support = old_support ^ stripes
    assert len(new_support) % 4 == 3
    for shift in range(n):
        overlap = sum((k + shift) % n in new_support for k in new_support)
        assert overlap % 2 == (shift == 0)
    assert {k % 2 for k in new_support} == {0, 1}

    def distinct_sites(*values):
        return len({min(v, p - v) for v in values}) == len(values)

    # Fix the first signed site to 1 by rotation. Six orderings give
    # the same word. The two diagonal lanes use reciprocal roots.
    anchored = sum(
        1 for v in powers
        if (w := (-1 - v) % p) in powers and distinct_sites(1, v, w)
    )
    ternaries = len(powers) * anchored // 6
    first = next(
        (k, powers[z]) for k in range(1, n)
        if (z := (1 + pow(omega, k, p)) % p) in powers
    )
    assert first == (41, 3282) and ternaries == 180224

    # Independent test of both local equations in the sheared model.
    def passes(first_lane, second_lane):
        direct = sum(first_lane) + sum(second_lane)
        inverse = -sum(pow(a, -1, p) for a in first_lane)
        inverse += sum(pow(a, -1, p) for a in second_lane)
        return direct % p == inverse % p == 0

    same_lane = 0
    mixed = 0
    for v in powers:
        w = (-1 - v) % p
        if w in powers:
            if distinct_sites(1, v, w):
                same_lane += passes((1, v, w), ()) + passes((), (1, v, w))
            if distinct_sites(v, w):
                mixed += passes((1,), (v, w)) + passes((v, w), (1,))
    assert same_lane == mixed == 0
    assert pow(5, (p - 1) // 2, p) == p - 1

    print(f"n={n}, p={p}, omega={omega}, signed site values={len(powers)}")
    print(f"binary seed weight={len(old_support)}, stripe period={period}, "
          f"new generator weight={1 + len(new_support)}")
    print(f"c=0: first 1+omega^a=omega^b at {first}, "
          f"anchored ordered triples={anchored}, per lane={ternaries}")
    print(f"c=0: positive shells through 6: q=2: 0, q=4: 0, q=6: {2 * ternaries}")
    print("c=1: positive shells through 6: q=2: 0, q=4: 0, q=6: 0")


if __name__ == "__main__":
    main()
