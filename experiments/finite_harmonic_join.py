"""Rational certificates for FINITE_HARMONIC_JOIN.md. Uses the standard library."""

from fractions import Fraction as Q
from math import ceil, floor, isqrt


def ln_bounds(x):
    """Bound log(x) for 1 <= x <= 2 by the atanh series and a geometric tail."""
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    low = sum(2 * t**j / j for j in range(1, 36, 2))
    return low, low + 2 * t**37 / (37 * (1 - t*t))


LOG_TWO = ln_bounds(Q(2))


def log2_bounds(x):
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**shift:
        shift -= 1
    low, high = ln_bounds(x / Q(2)**shift)
    return shift + low / LOG_TWO[1], shift + high / LOG_TWO[0]


def entropy_lower(x):
    return -x * log2_bounds(x)[1] - (1 - x) * log2_bounds(1 - x)[1]


def dimension_rate_upper(rho):
    return (1 + rho) * log2_bounds(1 + rho)[1] - rho * log2_bounds(rho)[0]


def harmonic_bound(D, s, rho, eps):
    """Certify the finite Jacobi band and bound log2 of the resulting code size."""
    degree = ceil(D * rho)
    width = isqrt(degree)
    assert width >= 2
    # The recurrence's a_i decreases and b_i increases with i.
    last_i = degree - 1
    first_j = degree - width + 2
    a = Q(D - 2 + last_i, D - 2 + 2 * last_i)
    b = Q(first_j, D - 2 + 2 * first_j)
    assert 4 * (1 - Q(1, width))**2 * a * b >= (s + eps)**2
    return log2_bounds(2 * (1 - s) / eps)[1] + D * dimension_rate_upper(Q(degree, D))


def main():
    a, b, h = Q(".035073"), Q(".067600"), Q(".0004")
    split = Q(".067")
    cap_s, cap_rho = Q(".0363"), Q(".00033")
    fiber_s, fiber_rho = Q(".0119"), Q(".0000355")
    eps = Q(".00001")
    for s, rho in ((cap_s, cap_rho), (fiber_s, fiber_rho)):
        assert 4*rho*(1+rho) > (s+eps)**2 * (1+2*rho)**2
    bucket_rate = entropy_lower(a) + a - Q(1, 4)
    assert bucket_rate > Q(".004299") and dimension_rate_upper(cap_rho) < Q(".004293")
    assert dimension_rate_upper(fiber_rho) < Q(".000576")

    # RELEVANT_AGREEMENT_CLOSURE.md counts relevant words below 1.99 times the minimum.
    theta_arg = Q(1, 57)
    theta_cap = 1 + 2 * theta_arg + 2 * theta_arg**4 / (1 - theta_arg**5)
    assert theta_cap**1000 * 57**34 < 2**249
    assert bucket_rate - dimension_rate_upper(cap_rho) > Q(".000006")
    assert b < Q("1.99") * Q(".034")

    # A finite check, with the worst allowed prime upper bound 2^(n/4+1).
    n = 2**42
    r = ceil(a*n)
    bucket_bits = n*entropy_lower(Q(r, n)) + r - n//4 - 1 - log2_bounds(Q(n+1))[1]
    assert harmonic_bound(n, cap_s, cap_rho, eps) < bucket_bits
    assert ceil(2*r*(1-cap_s))-1 <= floor(b*n)
    B_min = floor(split*n)+1
    extra_energy = floor(h*n) + isqrt(ceil(b*n)) + 1
    assert 1 - Q(B_min, B_min+2*extra_energy) <= fiber_s
    fiber_rate = Q(".000577")
    assert harmonic_bound(n+1, fiber_s, fiber_rho, eps) < n*fiber_rate

    theta_bits = log2_bounds(Q(15971224611, 15420489700))[1]
    radix_bits = log2_bounds(Q(56))[1]
    old_list = theta_bits/2 + split*radix_bits/4
    assert max(old_list, 3*old_list/2 - split/2) < Q(".15038")
    half_list = theta_bits/2 + (b/4 + h/2)*radix_bits
    padding = h + (1-b)*entropy_lower(h/(1-b))
    memory = max(half_list, 2*fiber_rate)
    gates = max(memory, (3*memory-b-padding+fiber_rate)/2)
    assert gates < Q(".15070") and memory < Q(".12462")
    print(f"Finite harmonic checks passed at n = {n}.")
    print(f"Certified exponent upper bounds, rounded for display: "
          f"gates {float(gates):.9f}, space {float(memory):.9f}")


if __name__ == "__main__":
    main()
