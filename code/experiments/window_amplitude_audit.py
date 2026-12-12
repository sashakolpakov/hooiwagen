"""Exhaust the coins and check the amplitudes of the modular-window preparation."""

from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb, sqrt
from operator import xor


def odd_bucket_decoder(words):
    """Split actual bit prefixes according to exact parity, most significant first."""
    if len(words) % 2 == 0:
        return None
    candidates = words
    for bit in reversed(range(max(words).bit_length())):
        zero = [x for x in candidates if not (x >> bit) & 1]
        candidates = zero if len(zero) % 2 else [x for x in candidates if (x >> bit) & 1]
    assert len(candidates) == 1
    return candidates[0]


def one_bit_decoder(words):
    if len(words) % 2 == 0:
        return None
    candidate = reduce(xor, words, 0)
    # In the tower these checks evaluate the physical word and its own hash.
    return candidate if candidate in words else None


def state_error(amplitudes):
    count = len(amplitudes)
    norm_sq = sum(a * a for a in amplitudes)
    return sqrt(float(1 - sum(amplitudes) ** 2 / (count * norm_sq)))


def clipping_factor(rho, copies, precision):
    total = Fraction(0)
    for missed in range(copies + 1):
        probability = comb(copies, missed) * (1 - rho) ** missed * rho ** (copies - missed)
        multiplier = min(1, Fraction(copies + 1, 2 * (copies - missed + 1)))
        rounded = Fraction(int(multiplier * 2**precision), 2**precision)
        total += probability * rounded
    return total


def main():
    keys = [0, 1, 2, 3, 5, 9, 15, 24]
    for size in range(len(keys) + 1):
        for part in combinations(keys, size):
            chosen = one_bit_decoder(part)
            assert chosen is None or chosen in part
            if size == 1:
                assert chosen == part[0]
    modulus, width = 256, 2
    slopes = list(range(1, modulus, 2))
    selected = {x: set() for x in keys}
    hits = 0
    for a in slopes:
        for b in range(modulus):
            bucket = [x for x in keys if (a * x + b) % modulus < width]
            chosen = odd_bucket_decoder(bucket)
            assert one_bit_decoder(bucket) == chosen  # Width two allows at most two keys.
            if chosen is None:
                continue
            hits += 1
            offset = (a * chosen + b) % modulus
            assert (offset - a * chosen) % modulus == b
            selected[chosen].add((a, offset))
    rates = [Fraction(len(selected[x]), len(slopes) * width) for x in keys]
    density = Fraction(len(keys) * width, modulus)
    assert min(rates) >= 1 - 2 * density and max(rates) <= 1
    assert Fraction(hits, len(slopes) * modulus) == density * sum(rates) / len(keys)
    assert state_error(rates) > 0
    projection_success = sum(rho * rho for rho in rates) / sum(rates)
    print(f"full parity {len(keys) % 2}, accepted seeds {hits}/{len(slopes) * modulus}")
    print(f"residual amplitudes {rates}")
    print(f"rectangle projection {float(projection_success):.6f}, trace error {state_error(rates):.8g}")
    for copies in (1, 4, 12, 32):
        precision = copies + 8
        corrected = [rho * clipping_factor(rho, copies, precision) for rho in rates]
        success = sum(a * a for a in corrected) / sum(rho * rho for rho in rates)
        q = 1 - min(rates)
        bound = float(q ** (copies + 1)) + (copies + 1) * float(4 * q * (1 - q)) ** (copies / 2)
        bound += 2 ** (1 - precision)
        assert all(Fraction(1, 2) <= y / x <= 1 for x, y in zip(rates, corrected))
        assert max(float(1 - 2 * y) for y in corrected) <= bound
        if bound < 1:
            assert state_error(corrected) <= bound / (1 - bound)
        print(f"{copies} copies, correction success {float(success):.6f}, trace error {state_error(corrected):.8g}")


if __name__ == "__main__":
    main()
