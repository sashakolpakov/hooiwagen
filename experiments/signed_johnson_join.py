"""Rational certificates for SIGNED_JOHNSON_JOIN.md. Uses the standard library."""

from fractions import Fraction as Q
from math import ceil, floor, isqrt

from finite_harmonic_join import entropy_lower, log2_bounds

W, U, V = map(Q, (".03604", ".000665", ".000130"))
S, EPS, CAP = map(Q, (".06618", ".000005", ".067310"))


def entropy_upper(probabilities):
    return sum(-x * log2_bounds(x)[0] for x in probabilities if x)


def sqrt_lower(x):
    return Q(isqrt((x.numerator << 128) // x.denominator), 2**64)


def finite_cap(n):
    """Return a certified energy cap, or None to select the spherical fallback."""
    if n < 2 or n & (n - 1):
        raise ValueError("The native degree must be a power of two, at least two.")
    k, i, j = ceil(W * n), floor(U * n), floor(V * n)
    side = 2 ** ((n.bit_length() - 1) // 3)
    a, b = i + side - 1, j + side - 1
    if not (j > 0 and a + b < k <= n // 2 and 2 * a + b < n and a + 2 * b < n):
        return None

    # Lower-bound squared entries across the entire box by bounding each factor.
    horizontal = Q((i + 1) * (k - a - b)**2 * (n - a - b + 1),
                   k**2 * (n - i - 2*j) * (n - i - 2*j + 1))
    diagonal = Q((i + 1) * j * (n - k - b + 1)**2,
                 k**2 * (n - i - 2*j + 2) * (n - i - 2*j + 1))
    fraction = Q(side - 1, side)
    top = 2 * fraction * sqrt_lower(horizontal) + 2 * fraction**2 * sqrt_lower(diagonal)
    rank_bits = 2 * log2_bounds(Q(side))[1] + n * entropy_upper((Q(a, n), Q(b, n), Q(n-a-b, n)))
    code_bits = rank_bits + log2_bounds((1 - S) / EPS)[1]
    bucket_bits = k + n * entropy_lower(Q(k, n)) - log2_bounds(Q(n + 1))[1] - Q(n, 4) - 1
    upper = ceil(2 * k * (1 - S)) - 1
    if top < S + EPS or bucket_bits <= code_bits or upper > floor(CAP * n):
        return None
    return upper


def rates(energy, odd, padding, radix, extra_bits):
    t = Q(1, radix)
    theta = 1 + 2*t + 2*t**4 / (1 - t**5)
    leaf_cap = (energy + odd) / 8 + padding
    volume = log2_bounds(theta)[1] + leaf_cap * log2_bounds(1/t)[1]
    memory = max(volume / 2, volume - odd / 2 - extra_bits)
    return max(memory, 3 * volume / 2 - odd - extra_bits), memory


def main():
    denominator = W**2 * (1 - U - 2*V)**2
    horizontal = U * (W - U - V)**2 * (1 - U - V) / denominator
    diagonal = U * V * (1 - W - V)**2 / denominator
    slope = 2 * (sqrt_lower(horizontal) + sqrt_lower(diagonal))
    assert slope > Q(".066205") > S + EPS
    assert entropy_upper((U, V, 1 - U - V)) < Q(".009844")
    assert W + entropy_lower(W) - Q(1, 4) > Q(".009871")
    assert 2 * W * (1 - S) < CAP
    assert finite_cap(64) is None
    certified = finite_cap(2**50)
    assert certified is not None

    pad, zeros, split = Q(".0017"), Q(".9661"), Q(".064")
    bits = pad + zeros * entropy_lower(pad / zeros)
    bounds = [rates(CAP, CAP, pad, 106, bits), rates(split, split, 0, 116, 0),
              rates(CAP, Q(".85") * CAP, 0, 116, 0)]
    gates, space = map(max, zip(*bounds))
    assert gates < Q(".140412") and space < Q(".102803")
    sparse_gates, sparse_space = rates(CAP/4, CAP/4, 0, 476, 0)
    assert sparse_gates < Q(".048376") and sparse_space < Q(".035055")
    print(f"PASS: slope {float(slope):.9f}, n=2^50 cap {certified}, "
          f"gates {float(gates):.9f}, space {float(space):.9f}")


if __name__ == "__main__":
    main()
