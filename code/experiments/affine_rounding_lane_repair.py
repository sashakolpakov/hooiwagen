"""Exact native carry and parity repair without enumerating lane digits."""

from fractions import Fraction
from itertools import combinations, pairwise, product
from math import comb, gcd, isqrt

from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpz_mat


def repair_blocks(n):
    blocks = set()
    size = 2
    while size <= n // 2:
        lanes = [tuple(range(j, n, n // size)) for j in range(n // size)]
        blocks.update(lanes)
        for first, second in combinations(lanes, 2):
            if 2 * size < n:
                blocks.add(tuple(sorted(first + second)))
        size *= 2
    return sorted(blocks, key=lambda indices: (len(indices), indices))


def gaussian_lane_pairs(n):
    half = n // 2
    return [
        (i, j, i + half, j + half)
        for i, j in combinations(range(half), 2)
        if i % (half // 2) != j % (half // 2)
    ]


def repair_basis(indices, weights, prime):
    pivot_inverse = pow(weights[indices[0]], -1, prime)
    rows = [[prime] + [0] * (len(indices) - 1)]
    for j, i in enumerate(indices[1:], 1):
        row = [0] * len(indices)
        row[0] = -pivot_inverse * weights[i] % prime
        row[j] = 1
        rows.append(row)
    reduced = fmpz_mat(rows).lll(gram="exact")
    assert abs(reduced.det()) == prime
    basis = [list(map(int, row)) for row in reduced.tolist()]
    orthogonal = []
    norms = []
    for row in basis:
        vector = list(map(Fraction, row))
        for previous, square in zip(orthogonal, norms):
            scale = dot(vector, previous) / square
            vector = [x - scale * y for x, y in zip(vector, previous)]
        orthogonal.append(vector)
        norms.append(energy(vector))
    return pivot_inverse, basis, orthogonal, norms


def nearest_plane(target, key, prime, repair):
    pivot_inverse, basis, orthogonal, norms = repair
    word = [key * pivot_inverse % prime] + [0] * (len(target) - 1)
    for row, vector, square in reversed(list(zip(basis, orthogonal, norms))):
        step = round(dot([x - y for x, y in zip(target, word)], vector) / square)
        word = [x + step * y for x, y in zip(word, row)]
    return word


def digit_lists(center, scope, pattern, bound):
    prescribed = dict(zip(scope, pattern))
    return [
        sorted(
            (
                (Fraction(digit - value) ** 2, digit)
                for digit in range(-bound, bound + 1)
                if i not in prescribed or digit % 2 == prescribed[i]
            ),
            key=lambda entry: (entry[0], abs(entry[1]), entry[1]),
        )
        for i, value in enumerate(center)
    ]


def edit_bound(exterior, options, slack):
    gaps = sorted(
        options[i][1][0] - options[i][0][0] for i in exterior if len(options[i]) > 1
    )
    count = 0
    for cost in gaps:
        if cost > slack:
            break
        slack -= cost
        count += 1
    return count


def exterior_catalog(exterior, options, slack):
    digits = []

    def visit(position, remaining):
        if position == len(exterior):
            yield tuple(digits), slack - remaining
            return
        values = options[exterior[position]]
        for cost, digit in values:
            extra = cost - values[0][0]
            if extra > remaining:
                break
            digits.append(digit)
            yield from visit(position + 1, remaining - extra)
            digits.pop()

    return visit(0, slack)


def optimal_tilt(raw, target, options):
    start = 0
    breakpoints = []
    for row, values in zip(raw, options):
        digits = sorted((digit for _, digit in values), reverse=row < 0)
        start += row * digits[0]
        for first, second in pairwise(digits):
            breakpoints.append((Fraction(first + second, row), row * (second - first)))
    if target < start or target > start + sum(step for _, step in breakpoints):
        return None
    for slope, step in sorted(breakpoints):
        start += step
        if start >= target:
            return slope
    return Fraction(0)


def tied_suffix_counts(differences, limit):
    suffix = [{0: 1} for _ in range(len(differences) + 1)]
    for j in reversed(range(len(differences))):
        diff = differences[j]
        assert diff >= 0
        counts = suffix[j + 1].copy()
        for score, multiplicity in suffix[j + 1].items():
            if score + diff <= limit:
                counts[score + diff] = counts.get(score + diff, 0) + multiplicity
        suffix[j] = counts
    return suffix


def tied_words(base, alternates, raw, slope, target, cap):
    residual = slope * (target - dot(raw, base))
    if residual.denominator != 1:
        return
    base = list(base)
    moves = []
    for i, pair in enumerate(alternates):
        if pair is not None and base[i] == pair[0]:
            other = pair[1]
            moves.append((i, other, other * other - base[i] * base[i]))
    if not moves:
        if dot(raw, base) == target:
            yield tuple(base)
        return
    if not slope:
        for choices in product((0, 1), repeat=len(moves)):
            word = base.copy()
            for active, (i, other, _) in zip(choices, moves):
                if active:
                    word[i] = other
            if dot(raw, word) == target:
                yield tuple(word)
        return
    residual = int(residual)
    if not 0 <= residual <= cap - energy(base):
        return
    suffix = tied_suffix_counts([diff for _, _, diff in moves], residual)

    def visit(j, remaining):
        if j == len(moves):
            yield tuple(base)
            return
        if remaining in suffix[j + 1]:
            yield from visit(j + 1, remaining)
        i, other, diff = moves[j]
        if remaining - diff in suffix[j + 1]:
            original = base[i]
            base[i] = other
            yield from visit(j + 1, remaining - diff)
            base[i] = original

    if residual in suffix[0]:
        yield from visit(0, residual)


def price_tilt_arm(
    cap, raw, target, scope, pattern, weights, prime, _blocks, max_edits
):
    positions = tuple(range(len(raw)))
    possible = digit_lists([0] * len(raw), scope, pattern, isqrt(cap))
    slope = optimal_tilt(raw, target, possible)
    if slope is None:
        return "floor", 0, 0, set(), None
    center = [slope * a / 2 for a in raw]
    options = digit_lists(center, scope, pattern, isqrt(cap))
    lower = slope * target - energy(center) + sum(values[0][0] for values in options)
    slack = cap - lower
    if slack < 0:
        return "floor", 0, 0, set(), None

    alternates = []
    no_ties = []
    congruence_gap = 0
    baseline = []
    for row, values in zip(raw, options):
        best_cost, best = values[0]
        values = [entry for entry in values if entry[0] <= best_cost + slack]
        tied = [digit for cost, digit in values[1:] if cost == best_cost]
        assert len(tied) <= 1
        baseline.append(best)
        for _, digit in values[1:]:
            congruence_gap = gcd(congruence_gap, row * (digit - best))
        alternates.append((best, tied[0]) if tied else None)
        no_ties.append([values[0]] + [x for x in values[1:] if x[0] > best_cost])

    residual = target - dot(raw, baseline)
    if (congruence_gap and residual % congruence_gap) or (
        not congruence_gap and residual
    ):
        return "gcd", 0, 0, set(), None
    edits = edit_bound(positions, no_ties, slack)
    if edits > max_edits:
        return "unresolved", 0, 0, set(), None
    words = set()
    visits = 0
    for base, _ in exterior_catalog(positions, no_ties, slack):
        visits += 1
        for word in tied_words(base, alternates, raw, slope, target, cap):
            assert dot(raw, word) == target and dot(word, weights) % prime == 0
            if any(word):
                assert energy(word) <= cap
                words.add(word)
    return "priced", visits, 0, words, (slope, edits, slack, sum(map(bool, alternates)))


def price_arm(cap, raw, target, scope, pattern, weights, prime, blocks, max_edits):
    raw_norm = energy(raw)
    center = tuple(Fraction(target * a, raw_norm) for a in raw)
    options = digit_lists(center, scope, pattern, isqrt(cap))
    floor_cost = [values[0][0] for values in options]
    centered_cap = cap - energy(center)
    slack = centered_cap - sum(floor_cost)
    if slack < 0:
        return "floor", 0, 0, set(), None

    choices = []
    for indices, exterior, repair in blocks:
        max_radius = centered_cap - sum(floor_cost[i] for i in exterior)
        if min(repair[-1]) <= 4 * max_radius:
            continue
        edits = edit_bound(exterior, options, slack)
        choices.append((edits, len(indices), indices, exterior, repair, max_radius))
    if not choices:
        return "unresolved", 0, 0, set(), None
    edits, _, indices, exterior, repair, max_radius = min(choices)
    if edits > max_edits:
        return "unresolved", 0, 0, set(), None

    result = set()
    visits = decodes = 0
    repair_target = [center[i] for i in indices]
    repair_row = [raw[i] for i in indices]
    repair_row_norm = energy(repair_row)
    for values, extra in exterior_catalog(exterior, options, slack):
        visits += 1
        remaining_target = target - sum(raw[i] * z for i, z in zip(exterior, values))
        discrepancy = remaining_target - dot(repair_row, repair_target)
        step = discrepancy / repair_row_norm
        radius = max_radius - extra - step * discrepancy
        if radius < 0:
            continue
        shifted = [
            c + step * row_value for c, row_value in zip(repair_target, repair_row)
        ]
        key = -sum(weights[i] * z for i, z in zip(exterior, values)) % prime
        decodes += 1
        suffix = nearest_plane(shifted, key, prime, repair)
        if sum((z - t) ** 2 for z, t in zip(suffix, shifted)) > radius:
            continue
        word = [0] * len(raw)
        for i, z in zip(exterior, values):
            word[i] = z
        for i, z in zip(indices, suffix):
            word[i] = z
        assert dot(word, weights) % prime == 0
        if (
            any(word)
            and energy(word) <= cap
            and dot(raw, word) == target
            and all(word[i] % 2 == b for i, b in zip(scope, pattern))
        ):
            result.add(tuple(word))
    return "priced", visits, decodes, result, (indices, edits, slack, max_radius)


def run(prime, omega, max_edits, support_bank=repair_blocks, price=price_arm):
    n = 16
    assert pow(omega, n, prime) == prime - 1
    weights = [pow(omega, i, prime) for i in range(n)]
    upper = min(map(energy, native_rows(prime, weights)))
    scope = tuple(range(4))
    blocks = [
        (
            indices,
            tuple(i for i in range(n) if i not in indices),
            repair_basis(indices, weights, prime),
        )
        for indices in support_bank(n)
    ]
    audit_records = []
    trial = None
    for cap in range(max(1, upper - 1), upper + 1):
        found = set()
        floor = integral_cut = priced = unresolved = visits = decodes = 0
        first = None
        for multiplier in (1, 2):
            raw = tuple(
                (multiplier * w + prime // 2) % prime - prime // 2 for w in weights
            )
            carry_bound = isqrt(cap * energy(raw)) // prime
            for carry, pattern in product(
                range(-carry_bound, carry_bound + 1), product((0, 1), repeat=len(scope))
            ):
                target = prime * carry
                status, leaves, calls, words, certificate = price(
                    cap,
                    raw,
                    target,
                    scope,
                    pattern,
                    weights,
                    prime,
                    blocks,
                    max_edits,
                )
                if status == "floor":
                    floor += 1
                elif status == "gcd":
                    integral_cut += 1
                elif status == "priced":
                    priced += 1
                else:
                    unresolved += 1
                visits += leaves
                decodes += calls
                if words:
                    if first is None:
                        first = (multiplier, carry, pattern, certificate)
                    found.update(words)
                audit_records.append((cap, raw, target, pattern, status, words))
        print(
            f"p={prime} cap={cap} floor={floor} gcd={integral_cut} priced={priced} unresolved={unresolved} "
            f"named_repairs={visits} decoder_calls={decodes} found={len(found)}"
        )
        if found:
            trial = cap, found, first
            break
    assert trial is not None
    cap, found, first = trial

    # An independent full-prime join runs after the blind choices and prices.
    audited = {x for x in SplitBall(prime, weights, cap).fiber(0, cap) if any(x)}
    assert min(map(energy, audited)) == cap
    assert found <= audited
    for local_cap, raw, target, pattern, status, words in audit_records:
        if status != "unresolved":
            assert words == {
                x
                for x in audited
                if energy(x) <= local_cap
                and dot(raw, x) == target
                and all(x[i] % 2 == b for i, b in zip(scope, pattern))
            }
    multiplier, carry, pattern, certificate = first
    print(
        f"  LLL={upper}, verified minimum={cap}, found={len(found)}/{len(audited)}, "
        f"multiplier={multiplier}, carry={carry}, pattern={pattern}, "
        f"certificate={certificate}"
    )


def many_tie_control():
    n = 128
    cap = n // 2
    raw = (1,) * n
    options = digit_lists([0] * n, (), (), isqrt(cap))
    slope = optimal_tilt(raw, cap, options)
    assert slope == 1
    tilted = digit_lists([slope / 2] * n, (), (), isqrt(cap))
    assert all(row[:2] == [(Fraction(1, 4), 0), (Fraction(1, 4), 1)] for row in tilted)
    count = tied_suffix_counts([1] * n, cap)[0][cap]
    assert count == comb(n, cap)
    assert next(tied_words((0,) * n, [(0, 1)] * n, raw, slope, cap, cap)) == (
        (0,) * cap + (1,) * cap
    )
    print(f"{n} simultaneous ties, loss-counter width {cap + 1}, exact count {count}")


if __name__ == "__main__":
    run(1153, 194, 1)
    run(47809, 21588, 4)
    print("Pairs of Gaussian lanes excluding a single degree-four lane")
    run(1153, 194, 2, gaussian_lane_pairs)
    print("Exact one-row tilt with tied digits contracted")
    run(47809, 21588, 4, price=price_tilt_arm)
    many_tie_control()
