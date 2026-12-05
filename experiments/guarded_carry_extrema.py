"""Price exact carry exclusions and witnesses through bounded score counters."""

import argparse
from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from typing import NamedTuple

from congruence_dither_anchors import SplitBall, dot, energy

BANK = (
    (1, 0),
    (2, 2),
    (3, 3),
    (5, 4),
    (7, 4),
    (11, 4),
    (17, 4),
    (23, 4),
    (31, 4),
    (47, 4),
    (61, 4),
    (89, 4),
    (127, 4),
)
FIXTURES = {
    "1153-3": (16, 1153, 194, 3),
    "1153-4": (16, 1153, 194, 4),
    "47809-7": (16, 47809, 21588, 7),
    "47809-8": (16, 47809, 21588, 8),
}


class ScoreHull(NamedTuple):
    low: int
    high: int
    step: int
    low_word: int
    high_word: int

    def contains(self, score):
        if self.step == 0:
            return score == self.low
        return self.low <= score <= self.high and (score - self.low) % self.step == 0


def guarded_extrema(raw, digits, cap, modulus, coarse_height):
    """Each state retains the exact score extrema and the affine lattice they generate.

    The key uses energy, the raw score modulo a small modulus, and a coarse
    integer score. For a fixed state, any attainable raw score lies in the
    clipped progression. Only its two extrema have stored physical witnesses.
    """
    scale = max(1, max(map(abs, raw)))
    coarse = [round(Fraction(coarse_height * a, scale)) for a in raw]
    bound = isqrt(cap)
    bits_per_digit = max(1, (2 * bound).bit_length())
    states = {(0, 0, 0): ScoreHull(0, 0, 0, 0, 0)}
    relaxations = 0
    peak = 1
    for j, (a, h, allowed) in enumerate(zip(raw, coarse, digits, strict=True)):
        moves = [
            (x * x, a * x % modulus, h * x, a * x, (x + bound) << (j * bits_per_digit))
            for x in allowed
        ]
        following = {}
        for (grade, residue, key), hull in states.items():
            for extra_grade, extra_residue, extra_key, shift, payload in moves:
                if grade + extra_grade > cap:
                    continue
                relaxations += 1
                following_key = (
                    grade + extra_grade,
                    (residue + extra_residue) % modulus,
                    key + extra_key,
                )
                low = hull.low + shift
                high = hull.high + shift
                old = following.get(following_key)
                if old is None:
                    following[following_key] = ScoreHull(
                        low,
                        high,
                        hull.step,
                        hull.low_word + payload,
                        hull.high_word + payload,
                    )
                    continue
                step = gcd(old.step, hull.step, low - old.low)
                following[following_key] = ScoreHull(
                    min(old.low, low),
                    max(old.high, high),
                    step,
                    hull.low_word + payload if low < old.low else old.low_word,
                    hull.high_word + payload if high > old.high else old.high_word,
                )
        states = following
        peak = max(peak, len(states))
    return states, relaxations, peak


def unpack_word(packed, dimension, cap):
    bound = isqrt(cap)
    bits_per_digit = max(1, (2 * bound).bit_length())
    mask = (1 << bits_per_digit) - 1
    return tuple(
        ((packed >> (j * bits_per_digit)) & mask) - bound for j in range(dimension)
    )


def classify_carry(hulls, score, dimension, cap):
    viable = False
    words = set()
    for hull in hulls:
        if not hull.contains(score):
            continue
        viable = True
        if score == hull.low:
            words.add(unpack_word(hull.low_word, dimension, cap))
        if score == hull.high:
            words.add(unpack_word(hull.high_word, dimension, cap))
    return viable, words


def replay(dimension, prime, root, cap):
    assert pow(root, dimension, prime) == prime - 1
    powers = tuple(pow(root, i, prime) for i in range(dimension))
    scope = 4
    bound = isqrt(cap)
    inputs = {}
    rows = {}
    carry_bounds = {}
    for multiplier in (1, 2):
        raw = tuple((multiplier * u + prime // 2) % prime - prime // 2 for u in powers)
        carry_bound = isqrt(cap * energy(raw)) // prime
        rows[multiplier] = raw
        carry_bounds[multiplier] = carry_bound
        for pattern in product((0, 1), repeat=scope):
            digits = tuple(
                tuple(
                    x
                    for x in range(-bound, bound + 1)
                    if i >= scope or x % 2 == pattern[i]
                )
                for i in range(dimension)
            )
            carries = set(range(-carry_bound, carry_bound + 1))
            inputs[multiplier, pattern] = raw, digits, carries
    chart_count = sum(len(carries) for _, _, carries in inputs.values())
    print(f"n={dimension} p={prime} B={cap} charts={chart_count}")
    recovered = set()
    cut_charts = set()
    hit_charts = {}
    relaxations_total = 0
    for modulus, coarse_height in BANK:
        if not any(carries for _, _, carries in inputs.values()):
            break
        cuts = occupied = relaxations = peak = tables = 0
        for (multiplier, pattern), (raw, digits, carries) in inputs.items():
            if not carries:
                continue
            tables += 1
            states, updates, table_peak = guarded_extrema(
                raw, digits, cap, modulus, coarse_height
            )
            relaxations += updates
            peak = max(peak, table_peak)
            hulls_by_residue = {}
            for (grade, residue, _), hull in states.items():
                if grade:
                    hulls_by_residue.setdefault(residue, []).append(hull)
            done = set()
            for k in carries:
                score = prime * k
                viable, words = classify_carry(
                    hulls_by_residue.get(score % modulus, ()), score, dimension, cap
                )
                if not viable:
                    cuts += 1
                    done.add(k)
                    cut_charts.add((multiplier, pattern, k))
                elif words:
                    occupied += 1
                    done.add(k)
                    hit_charts[multiplier, pattern, k] = words
                    recovered.update(words)
            carries.difference_update(done)
        relaxations_total += relaxations
        remaining = sum(len(carries) for _, _, carries in inputs.values())
        print(
            f"  mod={modulus:3} coarse={coarse_height} cuts={cuts:2} hits={occupied:2} "
            f"unresolved={remaining:3} words={len(recovered):2} "
            f"tables={tables:2} relaxations={relaxations:8} peak={peak}"
        )
    unresolved = {
        (multiplier, pattern, k)
        for (multiplier, pattern), (_, _, carries) in inputs.items()
        for k in carries
    }
    assert len(cut_charts) + len(hit_charts) + len(unresolved) == chart_count
    print(
        f"  total cuts={len(cut_charts)} hits={len(hit_charts)} unresolved={len(unresolved)} "
        f"words={len(recovered)} relaxations={relaxations_total}"
    )

    # The independent physical join runs only after every reported chart decision.
    native = set(SplitBall(prime, powers, cap).fiber(0, cap)) - {(0,) * dimension}
    audit = {}
    for word in native:
        pattern = tuple(x % 2 for x in word[:scope])
        for multiplier, raw in rows.items():
            k, remainder = divmod(dot(raw, word), prime)
            assert not remainder and abs(k) <= carry_bounds[multiplier]
            audit.setdefault((multiplier, pattern, k), set()).add(word)
    assert not cut_charts.intersection(audit)
    assert all(words <= audit.get(chart, set()) for chart, words in hit_charts.items())
    print(
        f"  audit native={len(native)} occupied={len(audit)} "
        f"unresolved_occupied={len(unresolved.intersection(audit))}"
    )
    return inputs, unresolved, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=FIXTURES, action="append")
    args = parser.parse_args()
    for name in args.fixture or FIXTURES:
        replay(*FIXTURES[name])


if __name__ == "__main__":
    main()
