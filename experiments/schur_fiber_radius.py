"""Verify an exact Schur list whose eight minimizers all occupy both halves."""

from itertools import product
from math import isqrt


def gaussian_disk(radius_squared):
    limit = isqrt(radius_squared)
    return [(a, b) for a, b in product(range(-limit, limit + 1), repeat=2)
            if a * a + b * b <= radius_squared]


def accepted(real_block, odd_block):
    a, b = real_block
    c, d = odd_block
    return (a + 4 * b + 2 * (c + 4 * d)) % 17 == 0


def replay():
    cap = 5
    output = set()
    for odd in gaussian_disk(cap):
        residual = cap - sum(x * x for x in odd)
        if any(odd):
            assert 9 * residual <= 4 * 17
        for even in gaussian_disk(residual):
            if accepted(even, odd):
                output.add((even[0], odd[0], even[1], odd[1]))
    direct = {z for z in product(range(-2, 3), repeat=4)
              if sum(x * x for x in z) <= cap
              and sum(2**j * x for j, x in enumerate(z)) % 17 == 0}
    assert output == direct
    output.discard((0, 0, 0, 0))
    assert len(output) == 8
    assert all(sum(x * x for x in z) == cap and any(z[::2]) and any(z[1::2])
               for z in output)
    print(f"projected_disk={len(gaussian_disk(cap))} minimum_squared={cap} mixed_ties={len(output)}")


if __name__ == "__main__":
    replay()
