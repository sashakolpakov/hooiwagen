"""Exact split-residue and homogeneous determinant checks, using Python only."""

from fractions import Fraction
from math import gcd, isqrt, prod


def split_roots(n, p, k):
    assert all(p % t for t in range(2, isqrt(p) + 1))
    root = next(a for a in range(2, p) if pow(a, n, p) == p - 1)
    # Hensel-lift through p^(2k), so one denominator H=p^k can be cleared.
    modulus = p
    for _ in range(1, 2 * k):
        mod2 = modulus * p
        error = (pow(root, n, mod2) + 1) // modulus
        derivative = n * pow(root, n - 1, p)
        root += modulus * (-error * pow(derivative, -1, p) % p)
        modulus = mod2
    roots = [pow(root, 2 * j + 1, modulus) for j in range(n)]
    assert len({a % p for a in roots}) == n
    assert all(pow(a, n, modulus) == modulus - 1 for a in roots)
    return roots, modulus


def norm_of_eight_minus_trace(n):
    # Minimal polynomial of zeta+1/zeta by repeated degree doubling.
    norm_real = 8
    degree = 1
    while degree < n // 2:
        norm_real = norm_real * norm_real - 2
        degree *= 2
    # Resultant with X^2-8X+1. Its roots are a and 1/a, so the result
    # is 2+a^n+a^(-n); the power traces obey the linear recurrence below.
    old, new = 2, 8
    for _ in range(1, n):
        old, new = new, 8 * new - old
    assert norm_real**2 == 2 + new
    return norm_real**2


def run(n, p):
    k, H = 0, 1
    while (p * H) ** 8 <= 2**n:
        H, k = H * p, k + 1
    assert k and H**8 <= 2**n < (p * H) ** 8
    roots, mod = split_roots(n, p, k)
    root = roots[0]
    chosen = {root, pow(root, -1, mod)}
    flipped = {-a % mod for a in chosen}
    assert chosen.isdisjoint(flipped) and flipped <= set(roots)

    # Divide the public ratio ideal by the actual scalar y, then clear
    # denominator H. CRT gives the required divisibility per component.
    public = [1 if a in chosen else H**2 if a in flipped else H for a in roots]
    hull = [gcd(e, H) for e in public]  # ideal sum with (H)
    assert prod(public) // prod(hull) == H**2
    assert any(H % e for e in public)  # H represents y after these scalings
    a, b = sorted(flipped)
    assert gcd(b - a, H) == 1  # 1, zeta surject onto the two failed checks

    # Intersection of W/2 and tau(W)/2, also after denominator clearing.
    w = [1 if a in chosen else H for a in roots]
    conjugate_w = [1 if a in flipped else H for a in roots]
    assert all(max(v, t) == H for v, t in zip(w, conjugate_w))
    norm = norm_of_eight_minus_trace(n)
    mean_power = Fraction(16**n, norm)  # GM(1+y)^n
    d = 16
    ratio_power = H**2 * mean_power
    assert d ** (d * n) * ratio_power ** (2 * d * (d - 1)) < 2 ** (
        n * (3 * d - 2) * (d - 1)
    )
    assert H**2 * Fraction(8**n, norm) < Fraction(17, 10) ** n
    print(f"n={n} p={p} k={k} H={H} relative_index={H**2} "
          f"sum_intersection=2R homogeneous_rank={d} trace_below=1.7")


if __name__ == "__main__":
    assert 15**120 > 2**467
    run(128, 257)
    run(256, 7681)
