"""Exact residue-block certificate for the near-critical width-one metric."""

from fractions import Fraction
from math import isqrt


def rail_diagonal(n, B):
    """Smallest odd A >= 1+2B cos(pi/n), using dyadic radical intervals."""
    assert n >= 4 and n & (n - 1) == 0
    precision = B.bit_length() + 32
    while True:
        scale = 1 << precision
        lower = upper = 0  # 2cos(pi/2)
        for _ in range(n.bit_length() - 2):
            lower = isqrt(scale * (2 * scale + lower))
            upper = isqrt(scale * (2 * scale + upper)) + 1
        lo = (B * lower + 2 * scale - 1) // (2 * scale)
        hi = (B * upper + 2 * scale - 1) // (2 * scale)
        if lo == hi:
            return 2 * lo + 1
        precision *= 2


def certifies(n, B):
    """Assumes A-B beta_1 >= 1; all comparisons below are rational."""
    assert n >= 128 and n & (n - 1) == 0
    d = n // 8
    ratio = (3 - Fraction(10, n*n)) ** -2
    s = 1 / (4 * (1 - ratio))
    factor = d * s / (d - 2)
    top = Fraction(20 * d*d * B, n**3) + 2*d*s
    return top**2 * factor**(d - 2) < 1


def ternary_minimum(n, A, B):
    """Independent exact cyclic trellis after the certified digit restriction."""
    best, count = None, 0
    for first in (-1, 0, 1):
        states = {(first, first != 0): (A * first**2, 1)}
        for _ in range(1, n):
            new = {}
            for (last, used), (cost, ways) in states.items():
                for v in (-1, 0, 1):
                    key = v, used or v != 0
                    price = cost + A * v*v - 2*B*last*v
                    old, multiplicity = new.get(key, (None, 0))
                    if old is None or price < old:
                        new[key] = price, ways
                    elif price == old:
                        new[key] = price, multiplicity + ways
            states = new
        for (last, used), (cost, ways) in states.items():
            if not used:
                continue
            cost += 2*B*last*first
            if best is None or cost < best:
                best, count = cost, ways
            elif cost == best:
                count += ways
    return best, count


def main():
    assert 7131**10 < 2**128 < 7132**10 and certifies(128, 7132)
    for n, diagonal in ((8, 3), (16, 5), (32, 17), (64, 129)):
        B = 1 << (n // 10)
        assert rail_diagonal(n, B) == diagonal > 2 * B
        assert ternary_minimum(n, diagonal, B) == (diagonal, 2*n)
    print("short rail B=2^floor(n/10), exact finite tests")
    for n in (128, 256, 512, 1024, 2048):
        B = 1 << (n // 10)
        A = rail_diagonal(n, B)
        assert B < A < 2 * B and certifies(n, B)
        minimum = 2 * B - (2 * B - A) * (n - 1)
        assert ternary_minimum(n, A, B) == (minimum, 2*n)
        print(f"n={n}  log2 B={n//10}  minimum={minimum}  shell={2*n}")
    print("original rail B=2^n (a failed certificate gives no conclusion)")
    for n in (8, 16, 32, 64, 128, 256):
        B = 1 << n
        A = rail_diagonal(n, B)
        if n >= 128:
            assert not certifies(n, B)
        else:
            print(f"n={n}  A={A}  best binary interval={2*B - (2*B-A)*(n-1)}")


if __name__ == "__main__":
    main()
