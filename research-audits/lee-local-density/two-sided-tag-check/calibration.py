"""Compare the even-tag screen with one exact perturbed decision at all 17^3 syndromes."""

from itertools import product
from math import isqrt


DEGREE = 8
PRIME = 17
ROOT = 3
BLOCK = 4
TAG_PRICE = 1
BASE_CAP = BLOCK + TAG_PRICE


def words_through(cap):
    def append_site(prefix, remaining):
        if len(prefix) == DEGREE:
            yield tuple(prefix), cap - remaining
            return
        limit = isqrt(remaining)
        for coefficient in range(-limit, limit + 1):
            prefix.append(coefficient)
            yield from append_site(prefix, remaining - coefficient * coefficient)
            prefix.pop()

    yield from append_site([], cap)


def label(word):
    return tuple(
        sum(c * pow(ROOT, exponent * i, PRIME) for i, c in enumerate(word)) % PRIME
        for exponent in (1, 3, 5)
    )


def compatible_multipliers(first, tag):
    possibilities = []
    for x_value, y_value in zip(first, tag):
        if y_value:
            possibilities.append([x_value * pow(y_value, -1, PRIME) % PRIME])
        elif x_value:
            return
        else:
            possibilities.append(range(PRIME))
    yield from product(*possibilities)


def block_mask(word):
    return sum(
        (sum(word[j::BLOCK]) % 2) << j
        for j in range(BLOCK)
    )


def main():
    assert pow(ROOT, DEGREE, PRIME) == PRIME - 1
    # In integer units of 1/32 the calibration cap is 32h-2. Every passing
    # track has native squared length at most floor((32h-2)/(32a-1)).
    calibration_cap = 32 * BASE_CAP - 2
    native_cap = max(BASE_CAP, calibration_cap // (32 * TAG_PRICE - 1))
    slots = [(cost, block_mask(word), label(word)) for word, cost in words_through(native_cap)]
    direct, calibrated, roots = set(), set(), set()
    considered = 0
    for y_cost, y_mask, y_label in slots:
        # V is the all-ones length-four mask. V times any mask is either
        # all ones or zero, according to its total parity.
        odd = y_mask.bit_count() % 2
        wanted = (1 << BLOCK) - 1 if odd else 0
        for x_cost, x_mask, x_label in slots:
            if x_mask != wanted or x_cost + y_cost == 0:
                continue
            at_base = x_cost + TAG_PRICE * y_cost <= BASE_CAP
            at_calibration = 32 * x_cost + (32 * TAG_PRICE - 1) * y_cost <= calibration_cap
            if not (at_base or at_calibration):
                continue
            considered += 1
            for multiplier in compatible_multipliers(x_label, y_label):
                if at_base and y_cost and not odd:
                    direct.add(multiplier)
                if at_base and y_cost == 1:
                    roots.add(multiplier)
                if at_calibration:
                    calibrated.add(multiplier)
    assert calibrated == direct
    assert (0, 0, 0) in calibrated and roots - calibrated and direct & roots
    print(f"syndromes={PRIME**3} parity-and-energy pairs={considered}")
    print(f"even-tag positives={len(direct)} calibration positives={len(calibrated)} "
          f"root-positive syndromes={len(roots)} overlap={len(direct & roots)}")
    print("all calibration decisions match")


if __name__ == "__main__":
    main()
