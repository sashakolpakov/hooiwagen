"""Optimize a cyclic difference step from the exact AP imports of an overflow."""

from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import pairwise, product
from math import comb, gcd

from flint import fmpz
from native_ap_edge_separator import physical_edges, progressive_schedule
from native_weighted_progression_closure import (
    Term,
    Work,
    acquire_terms,
    interval_sum,
    squared_terms,
    suffix_histograms,
    support_hull,
)


@dataclass
class Price:
    pair_shapes: int = 0
    slabs: int = 0
    phase_cells: int = 0
    states: int = 0
    arcs: int = 0
    pair_checks: int = 0
    phase_masks: int = 0
    breakpoints: int = 0
    carry_tests: int = 0


def fold_terms(terms, prime, cap):
    visits = sum(term.high // prime - term.low // prime + 1 for term in terms)
    if visits > cap:
        return None
    output = []
    for term in terms:
        for wrap in range(term.low // prime, term.high // prime + 1):
            offset = wrap * prime
            part = term.clipped(offset, offset + prime - 1)
            if part is not None:
                output.append(part.shifted(-offset))
    return output


def correlation_slabs(left, right, prime, low, high, price, dilations):
    shapes = [
        (f, g.shifted(wrap * prime), speed, factor)
        for speed, factor in dilations
        for f, g, wrap in product(left, right, range(-speed, 1))
    ]
    price.pair_shapes += len(shapes)
    cuts = {low, high + 1}
    for f, g, speed, _ in shapes:
        for difference in (
            f.low - g.low,
            f.high - g.high,
            f.low - g.high,
            f.high - g.low,
        ):
            h = difference // speed
            cuts.update(k for k in (h, h + 1) if low < k <= high)
    for start, stop in pairwise(sorted(cuts)):
        conditions = defaultdict(list)
        price.pair_checks += len(shapes)
        for f, g, speed, factor in shapes:
            shifted = speed * start
            if f.high < g.low + shifted or g.high + shifted < f.low:
                continue
            lower = (0, f.low) if f.low >= g.low + shifted else (speed, g.low)
            upper = (0, f.high) if f.high <= g.high + shifted else (speed, g.high)
            origin = (0, f.low) if f.step >= g.step else (speed, g.low)
            step = max(f.step, g.step)
            phase_step = min(f.step, g.step)
            divisor = gcd(phase_step, speed)
            difference = f.low - g.low
            if difference % divisor:
                continue
            phase_step //= divisor
            phase = 0
            if phase_step > 1:
                phase = (
                    difference
                    // divisor
                    * pow(speed // divisor, -1, phase_step)
                    % phase_step
                )
            weight = f.weight * g.weight * factor
            key = phase_step, phase
            conditions[key].append(
                (upper[0] - origin[0], upper[1] - origin[1], step, weight)
            )
            conditions[key].append(
                (lower[0] - origin[0], lower[1] - 1 - origin[1], step, -weight)
            )
        price.slabs += 1
        yield start, stop - 1, conditions


def phase_cells(conditions):
    interior = set()
    for step, residue in conditions:
        depth = step.bit_length() - 1
        for i in range(depth):
            period = 1 << i
            interior.add((period, residue % period))
    pending = [(1, 0)]
    while pending:
        period, residue = pending.pop()
        if (period, residue) in interior:
            pending.append((2 * period, residue + period))
            pending.append((2 * period, residue))
        else:
            yield period, residue


def max_floor_sum(forms, low, high, phase_step, phase, price):
    constant = 0
    linear = defaultdict(int)
    comparators = defaultdict(list)
    for slope, offset, step, weight in forms:
        if slope == 0:
            constant += weight * (offset // step)
            continue
        if slope < 0:
            offset = step - 1 - offset
            weight = -weight
            slope = -slope
        depth = step.bit_length() - 1
        quotient, residual = divmod(offset, step)
        constant += weight * quotient
        linear[depth] += slope * weight
        for level in range(1, slope + 1):
            threshold = (level * step - residual + slope - 1) // slope
            if threshold < step:
                comparators[depth].append((threshold, weight))

    phase_depth = phase_step.bit_length() - 1
    bits = max(1, high.bit_length(), phase_depth, max(linear, default=0))
    thresholds = [(depth, t) for depth, row in comparators.items() for t, _ in row]
    thresholds.extend(((bits, low), (bits, high + 1)))
    cuts = []
    price.breakpoints += (bits + 1) * len(thresholds)
    for depth in range(bits + 1):
        power = 1 << depth
        cuts.append(
            sorted({0, power, *(t % power for d, t in thresholds if d >= depth)})
        )

    states = {0: (constant, 0)}
    for i in range(bits):
        following = {}
        fixed = i < phase_depth
        choices = (((phase >> i) & 1),) if fixed else (0, 1)
        linear_cost = sum(
            weight << (i - depth) for depth, weight in linear.items() if depth <= i
        )
        price.states += len(states)
        for score, neg_prefix in states.values():
            for bit in choices:
                price.arcs += 1
                prefix = -neg_prefix + (bit << i)
                if i + 1 == bits and not low <= prefix <= high:
                    continue
                price.carry_tests += len(comparators[i + 1])
                adjustment = sum(
                    weight for t, weight in comparators[i + 1] if prefix >= t
                )
                value = score + bit * linear_cost + adjustment, -prefix
                cell = bisect_right(cuts[i + 1], prefix) - 1
                if cell not in following or value > following[cell]:
                    following[cell] = value
        states = following
    return max(states.values(), default=None)


def maximum_correlation(left, right, prime, low, high, dilations=((1, 1),)):
    assert 0 <= low <= high < prime
    assert all(
        0 <= t.low <= t.high < prime and t.step > 0 and not t.step & (t.step - 1)
        for t in (*left, *right)
    )
    price = Price()
    best = None
    for a, b, conditions in correlation_slabs(
        left, right, prime, low, high, price, dilations
    ):
        for step, phase in phase_cells(conditions):
            if a + (phase - a) % step > b:
                continue
            price.phase_cells += 1
            price.phase_masks += len(conditions)
            forms = [
                form
                for (modulus, residue), pieces in conditions.items()
                if modulus <= step and phase % modulus == residue
                for form in pieces
            ]
            result = max_floor_sum(forms, a, b, step, phase, price)
            if result is not None and (best is None or result > best):
                best = result
    assert best is not None
    return best[0], -best[1], price


def sparse_difference(terms, shift, prime, cap, order=1):
    signed = []
    for j in range(order + 1):
        scaled = (-1) ** j * comb(order, j)
        moved = fold_terms(
            [term.shifted(j * shift % prime) for term in terms], prime, 2 * len(terms)
        )
        assert moved is not None
        signed.extend(Term(t.low, t.high, t.step, scaled * t.weight) for t in moved)
    work = Work()
    squares = squared_terms(signed, work)
    energy = interval_sum(squares, 0, prime - 1, work)
    support = {}
    pending = [(0, prime - 1)]
    while pending:
        lo, hi = pending.pop()
        work.tests += 1
        if interval_sum(squares, lo, hi, work) == 0:
            continue
        if lo == hi:
            if len(support) == cap:
                return None, energy, work
            support[lo] = sum(term.count_at(lo) for term in signed)
            continue
        middle = (lo + hi) // 2
        pending.extend(((lo, middle), (middle + 1, hi)))
    assert sum(value * value for value in support.values()) == energy
    return support, energy, work


def count_from_difference(total, difference, shift, target, prime):
    inverse = pow(shift, -1, prime)
    correction = sum(
        (prime - ((key - target) * inverse % prime)) * weight
        for key, weight in difference.items()
        if key % prime != target % prime
    )
    count, remainder = divmod(total - correction, prime)
    assert remainder == 0 and count >= 0
    return count


def green_coefficients(prime, order):
    coefficients = [Fraction(prime - 1, 2 * prime), Fraction(-1, prime)]
    for _ in range(1, order):
        following = [Fraction(0)] * (len(coefficients) + 1)
        for i, coefficient in enumerate(coefficients):
            following[i + 1] += coefficient
            if i:
                following[i] += coefficient
        following[0] -= (
            sum(c * comb(prime, i + 1) for i, c in enumerate(following)) / prime
        )
        coefficients = following
    return coefficients


def count_from_higher_difference(total, difference, shift, target, prime, order):
    inverse = pow(shift, -1, prime)
    green = green_coefficients(prime, order)
    value = Fraction(total, prime)
    for key, weight in difference.items():
        index = (target - key) * inverse % prime
        value += weight * sum(c * comb(index, i) for i, c in enumerate(green))
    assert value.denominator == 1 and value >= 0
    return int(value)


def second_difference_control():
    prime = 65_537
    width = 1 << 14
    terms = [Term(0, width - 2, 2, 2), Term(1, width - 1, 2, 1)]
    maximum, shift, price = maximum_correlation(
        terms, terms, prime, 1, prime - 1, ((1, 8), (2, -2))
    )
    difference, energy, _ = sparse_difference(terms, shift, prime, 8, order=2)
    assert (
        shift == 2
        and len(difference) == 8
        and energy == 30 * (width // 2) - maximum == 20
    )
    assert (
        count_from_higher_difference(3 * width // 2, difference, shift, 8192, prime, 2)
        == 2
    )
    print(
        f"second-order selector: h={shift}, energy={energy}, atoms={len(difference)}, {price}"
    )


def normalize_terms(terms, target, prime):
    origin, _, stride = support_hull(terms)
    assert stride % prime
    normalized = [
        Term(
            (t.low - origin) // stride,
            (t.high - origin) // stride,
            1 if t.size == 1 else t.step // stride,
            t.weight,
        )
        for t in terms
    ]
    return normalized, (target - origin) * pow(stride, -1, prime) % prime


def difference_graph(graph, prime, shift, cap):
    tables = [{} for _ in range(len(graph) + 1)]
    accepting = {target for _, target, _, _ in graph[-1]}
    tables[-1] = {target: (1, {0: 1, shift: -1}) for target in accepting}
    contributions = 0
    peak = 2 if accepting else 0
    if peak > cap:
        return None, contributions, peak
    for i in range(len(graph) - 1, -1, -1):
        totals = defaultdict(int)
        cancellations = defaultdict(lambda: defaultdict(int))
        for source, target, _, delta in graph[i]:
            count, difference = tables[i + 1].get(target, (0, {}))
            totals[source] += count
            contributions += len(difference)
            for key, weight in difference.items():
                cancellations[source][(key + delta) % prime] += weight
        for source, count in totals.items():
            cleaned = {k: v for k, v in cancellations[source].items() if v}
            if len(cleaned) > cap:
                return None, contributions, len(cleaned)
            tables[i][source] = count, cleaned
            peak = max(peak, len(cleaned))
    return tables, contributions, peak


def read_path(graph, tables, source, target, prime, shift, rank):
    output = []
    for i, edges in enumerate(graph):
        for first, child, digit, delta in edges:
            if first != source:
                continue
            count, atoms = tables[i + 1].get(child, (0, {}))
            completions = count_from_difference(
                count, atoms, shift, target - delta, prime
            )
            if rank < completions:
                output.append(digit)
                target -= delta
                source = child
                break
            rank -= completions
        else:
            raise AssertionError("rank escaped its exact path partition")
    assert not rank and not target % prime
    return output


def pinned_native_grade(n, prime, signs):
    assert fmpz(prime).is_prime() and pow(2, n, prime) == prime - 1
    width = 1 << signs
    origin = (1 << (signs + 1)) + 1
    raw = [
        Term(origin, origin + 4 * (width - 2), 8, 2),
        Term(origin + 4, origin + 4 * (width - 1), 8, 1),
    ]
    terms, goal = normalize_terms(raw, 0, prime)
    failed_ap = Work()
    assert acquire_terms(terms, 1, failed_ap) is None
    maximum, shift, price = maximum_correlation(terms, terms, prime, 1, prime - 1)
    square_work = Work()
    square = interval_sum(squared_terms(terms, square_work), 0, prime - 1, square_work)
    difference, energy, sparse_price = sparse_difference(terms, shift, prime, 4)
    assert shift == 2 and energy == 2 * (square - maximum) == 10
    assert difference == {0: 2, 1: 1, width: -2, width + 1: -1}
    assert count_from_difference(3 * width // 2, difference, shift, goal, prime) == 2

    # High-to-low signs make each remaining histogram a full contiguous suffix.
    graph = [
        [
            (0, 0, (i, digit, 0), bit * (1 << (i - 1)))
            for bit, digit in enumerate((-1, 1))
        ]
        for i in range(signs, 1, -1)
    ]
    graph.append([(0, 0, (1, -1, -1), 0), (0, 0, (1, -1, 0), 0), (0, 0, (1, 1, 0), 1)])
    tables, writes, peak = difference_graph(graph, prime, shift, 4)
    assert tables[0][0] == (3 * width // 2, difference)
    guide = (2, -1, *(0,) * (n - 2))
    assert sum(digit << i for i, digit in enumerate(guide)) % prime == 0
    pairs = set()
    for rank in range(2):
        word = [0] * n
        word[0], word[signs + 1] = -1, 2
        anchor = [1, *(0,) * (n - 1)]
        for i, digit, anchor_digit in read_path(
            graph, tables, 0, goal, prime, shift, rank
        ):
            word[i] = digit
            anchor[i] = anchor_digit
        opposite = tuple(a - f for a, f in zip(anchor, word))
        assert (
            sum(x * x for x in anchor) <= 2
            and sum(y * y for y in opposite) <= signs + 8
        )
        assert all(g // 2 <= x <= (g + 1) // 2 for g, x in zip(guide, anchor))
        assert sum(f * f for f in word) == signs + 5
        assert sum(f << i for i, f in enumerate(word)) % prime == 0
        pairs.add((tuple(anchor), opposite))
    assert len(pairs) == 2
    print(
        f"degree={n} paired grade={signs + 5}, width=2^{signs}, h={shift}, energy={energy}, "
        f"{price}, sparse={sparse_price}, writes={writes}, peak={peak}, "
        f"AP-fail CRT/sums={failed_ap.crt}/{failed_ap.sums}, square CRT/sums={square_work.crt}/{square_work.sums}"
    )


def first_shell_check():
    n, prime, root, grade = 8, 3217, 279, 11
    weights = tuple(pow(root, i, prime) for i in range(n))
    raw = tuple((w + prime // 2) % prime - prime // 2 for w in weights)
    graph = physical_edges(n, grade, 6, 6)
    graph, _, setup = progressive_schedule(
        graph, prime, weights, grade, [(2, m) for m in (1, 3, 5, 7, 11)], True, 32
    )
    scored = [
        [(a, b, digit, digit * raw[i]) for a, b, digit in edges]
        for i, edges in enumerate(graph)
    ]
    histograms, work = suffix_histograms(scored, 32)
    terms = fold_terms(histograms[0][(0, 0)], prime, 64)
    _, step, price = maximum_correlation(terms, terms, prime, 1, prime - 1)
    difference, energy, sparse_price = sparse_difference(terms, step, prime, 64)
    assert difference is not None
    count = count_from_difference(
        sum(term.size * term.weight for term in terms), difference, step, 0, prime
    )
    assert count == 2
    tables, writes, peak = difference_graph(scored, prime, step, 64)
    assert tables[0][(0, 0)] == (
        sum(term.size * term.weight for term in terms),
        difference,
    )
    words = set()
    for rank in range(count):
        word = tuple(read_path(scored, tables, (0, 0), 0, prime, step, rank))
        assert sum(x * x for x in word) == grade
        assert sum(a * b for a, b in zip(word, weights)) % prime == 0
        words.add(word)
    assert len(words) == count
    print(
        f"degree8 minimum chart: count={count}, h={step}, energy={energy}, setup={setup}, imports={work.imports}, {price}, narrow={sparse_price}, writes={writes}, peak={peak}"
    )


if __name__ == "__main__":
    pinned_native_grade(16, 65_537, 14)
    pinned_native_grade(64, 67_280_421_310_721, 44)
    first_shell_check()
    second_difference_control()
