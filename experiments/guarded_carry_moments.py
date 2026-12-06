"""Check interior carry certificates on a synthetic cell and one native arm."""

import argparse
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb

from congruence_dither_anchors import SplitBall, dot, energy
from guarded_carry_extrema import BANK, FIXTURES, guarded_extrema, replay


@cache
def translation(offset, order):
    return tuple(
        tuple(comb(i, j) * offset ** (i - j) for j in range(i + 1))
        for i in range(order + 1)
    )


def shift(moments, rows):
    return tuple(sum(c * v for c, v in zip(row, moments)) for row in rows)


def suffix_moments(raw, coarse, digits, cap, modulus, order):
    """Track moments of the integer raw quotient conditional on its residue."""
    suffix = [None] * len(raw) + [{(0, 0, 0): (1,) + (0,) * order}]
    relaxations = 0
    for i in reversed(range(len(raw))):
        moves = []
        for digit in digits[i]:
            quotient, residue = divmod(raw[i] * digit, modulus)
            moves.append(
                (
                    digit * digit,
                    residue,
                    coarse[i] * digit,
                    translation(quotient, order),
                    translation(quotient + 1, order),
                )
            )
        out = {}
        for (grade, residue, coarse_score), moments in suffix[i + 1].items():
            for cost, increment, coarse_increment, no_wrap, wrap in moves:
                if grade + cost > cap:
                    continue
                aggregate = residue + increment
                key = grade + cost, aggregate % modulus, coarse_score + coarse_increment
                updated = shift(moments, no_wrap if aggregate < modulus else wrap)
                old = out.get(key)
                out[key] = (
                    updated
                    if old is None
                    else tuple(a + b for a, b in zip(old, updated, strict=True))
                )
                relaxations += 1
        suffix[i] = out
    return suffix, relaxations


def positive_semidefinite(matrix):
    """Exact PSD test by rational Schur complements."""
    while matrix:
        pivot = None
        for i, row in enumerate(matrix):
            if row[i] < 0 or (row[i] == 0 and any(row)):
                return False
            if row[i] > 0:
                pivot = i
        if pivot is None:
            return True
        remaining = [i for i in range(len(matrix)) if i != pivot]
        scale = Fraction(matrix[pivot][pivot])
        matrix = [
            [
                matrix[i][j] - matrix[i][pivot] * matrix[pivot][j] / scale
                for j in remaining
            ]
            for i in remaining
        ]
    return True


def centered_cell(table, grade, coarse_score, target, modulus):
    quotient, residue = divmod(target, modulus)
    moments = table.get((grade, residue, coarse_score))
    if moments is None:
        return None
    return shift(moments, translation(-quotient, len(moments) - 1))


def excludes_target(moments, degree):
    if moments is None:
        return True
    matrix = [
        [moments[i + j] - int(i == j == 0) for j in range(degree + 1)]
        for i in range(degree + 1)
    ]
    return not positive_semidefinite(matrix)


def proves_target(moments, degree):
    if moments is None:
        return False
    negative_matrix = [
        [moments[i + j + 2] - moments[i + j] for j in range(degree + 1)]
        for i in range(degree + 1)
    ]
    return not positive_semidefinite(negative_matrix)


def recover(raw, coarse, digits, suffix, grade, coarse_score, target, modulus, degree):
    word = []
    for i, allowed in enumerate(digits):
        for digit in allowed:
            remaining_grade = grade - digit * digit
            remaining_coarse = coarse_score - coarse[i] * digit
            remaining_target = target - raw[i] * digit
            moments = centered_cell(
                suffix[i + 1],
                remaining_grade,
                remaining_coarse,
                remaining_target,
                modulus,
            )
            if proves_target(moments, degree):
                word.append(digit)
                grade, coarse_score, target = (
                    remaining_grade,
                    remaining_coarse,
                    remaining_target,
                )
                break
        else:
            raise AssertionError("a positive parent must have a positive child")
    assert (grade, coarse_score, target) == (0, 0, 0)
    return tuple(word)


def check_synthetic(degree):
    raw, coarse = (2, 3), (0, 0)
    digits = ((-1, 1),) * len(raw)
    modulus = 1
    suffix, _ = suffix_moments(raw, coarse, digits, 2, modulus, 2 * degree + 2)
    hulls = guarded_extrema(raw, digits, 2, modulus, 0)[0]
    hull = hulls[2, 0, 0]
    assert hull.low == -5 and hull.high == 5 and hull.step == 2
    assert hull.contains(1) and hull.contains(3)
    missing = excludes_target(centered_cell(suffix[0], 2, 0, 3, modulus), degree)
    present = proves_target(centered_cell(suffix[0], 2, 0, 1, modulus), degree)
    if degree >= 4:
        assert missing and present
    word = (
        recover(raw, coarse, digits, suffix, 2, 0, 1, modulus, degree)
        if present
        else None
    )
    assert word is None or word == (-1, 1)
    print(f"synthetic interior exclusion={missing} witness={word}")


def check_native(degree):
    _, prime, _, cap = FIXTURES["1153-4"]
    inputs, unresolved, audit = replay(*FIXTURES["1153-4"])
    assert len(unresolved) == 1
    chart = min(unresolved)
    multiplier, pattern, carry = chart
    raw, digits, _ = inputs[multiplier, pattern]
    modulus, height = BANK[-1]
    scale = max(map(abs, raw))
    coarse = tuple(round(Fraction(height * a, scale)) for a in raw)
    target = carry * prime
    hulls = guarded_extrema(raw, digits, cap, modulus, height)[0]
    suffix, updates = suffix_moments(raw, coarse, digits, cap, modulus, 2 * degree + 2)
    assert hulls.keys() == suffix[0].keys()
    candidates = [
        (grade, coarse_score)
        for (grade, residue, coarse_score), hull in hulls.items()
        if grade and residue == target % modulus and hull.contains(target)
    ]
    assert len(candidates) == 1 and all(
        target
        not in (
            hulls[grade, target % modulus, coarse_score].low,
            hulls[grade, target % modulus, coarse_score].high,
        )
        for grade, coarse_score in candidates
    )
    excluded = 0
    witnesses = set()
    for grade, coarse_score in candidates:
        moments = centered_cell(suffix[0], grade, coarse_score, target, modulus)
        assert moments is not None and moments[:3] == (4, 0, 2)
        excluded += excludes_target(moments, degree)
        if proves_target(moments, degree):
            word = recover(
                raw,
                coarse,
                digits,
                suffix,
                grade,
                coarse_score,
                target,
                modulus,
                degree,
            )
            assert energy(word) == grade and dot(raw, word) == target
            witnesses.add(word)
    assert witnesses and witnesses <= audit[chart]
    assert excluded < len(candidates) or not audit[chart]
    print(
        f"native chart={chart} degree={degree} candidate_cells={len(candidates)} "
        f"excluded_cells={excluded} witnesses={sorted(witnesses)} updates={updates}"
    )


def check_frequency_cutoff():
    n, prime, root, cap = FIXTURES["47809-8"]
    weights = [pow(root, i, prime) for i in range(n)]
    native = {
        word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)
    }
    first = min(native, key=lambda word: (energy(word), word))
    support = [i for i in range(n) if first[i]]
    assert len(support) == energy(first) == cap

    def mean(sites):
        terms = [
            tones
            for tones in product((-1, 0, 1), repeat=len(sites))
            if sum(weights[i] * tone for i, tone in zip(sites, tones)) % prime == 0
        ]
        numerator = sum(2 ** tones.count(0) for tones in terms)
        return Fraction(numerator, 4 ** len(sites)), {t for t in terms if any(t)}

    for omitted in support:
        assert mean([i for i in support if i != omitted]) == (Fraction(1, 128), set())
    moment, terms = mean(support)
    assert moment == Fraction(129, 32768)
    assert terms == {tuple(sign * first[i] for i in support) for sign in (-1, 1)}
    print(
        f"frequency cutoff p={prime}: seven-site mean 1/128, eight-site mean {moment}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=4)
    args = parser.parse_args()
    if args.degree < 0:
        parser.error("--degree must be nonnegative")
    check_synthetic(args.degree)
    check_native(args.degree)
    check_frequency_cutoff()


if __name__ == "__main__":
    main()
