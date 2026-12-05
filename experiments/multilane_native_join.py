"""Verify native joins and shared no-lift cuts on conductor lane shadows."""

from collections import defaultdict
from itertools import product
from math import gcd, isqrt

from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from native_weighted_progression_closure import Term, Work, acquire_terms, support_hull
from z3 import UGE, ULE, And, BitVec, Not, Or, SolverFor, URem, sat, unsat


def lane_terms(weights, budget, cap):
    table = {0: [Term(0, 0, 1, 1)]}
    work = Work()
    for weight in weights:
        imported = defaultdict(list)
        for grade, terms in table.items():
            for digit in range(-isqrt(budget - grade), isqrt(budget - grade) + 1):
                imported[grade + digit * digit].extend(
                    t.shifted(digit * weight) for t in terms
                )
                work.imports += len(terms)
        table = {}
        for grade, terms in imported.items():
            pieces = acquire_terms(terms, cap, work)
            if pieces is None:
                raise AssertionError(f"Unresolved lane at energy {grade}")
            table[grade] = pieces
            work.maximum = max(work.maximum, len(pieces))
    return table, work


def lane_hull(weights, budget):
    table = {0: (0, 0, 0)}
    for weight in weights:
        following = {}
        for grade, (low, high, step) in table.items():
            cap = isqrt(budget - grade)
            for digit in range(-cap, cap + 1):
                e = grade + digit * digit
                a, b = low + digit * weight, high + digit * weight
                if e in following:
                    old_a, old_b, old_step = following[e]
                    following[e] = (
                        min(a, old_a),
                        max(b, old_b),
                        gcd(step, old_step, a - old_a),
                    )
                else:
                    following[e] = (a, b, step)
        table = following
    return {e: [Term(a, b, step or 1, 1)] for e, (a, b, step) in table.items()}


def named_lane(weights, prime, grade, label):
    # Finite audit of the bounded-radius lane decoder. The proof uses a named
    # native-subfield decode for the general algorithm.
    words = [
        word
        for value, word in ball(len(weights), grade)
        if value == grade and dot(weights, word) % prime == label
    ]
    assert len(words) <= 1
    return words[0] if words else None


def named_cell(weights, prime, cap, center):
    assert weights[0] == 1
    matches = [
        word
        for _, word in ball(len(weights), cap)
        if dot(weights, word) % prime == center
    ]
    assert len(matches) <= 1
    return matches[0] if matches else None


def cell_grade(seed, grade, low, high, center):
    if seed is None:
        return {}
    square = grade - energy(seed[1:])
    if square < 0 or isqrt(square) ** 2 != square:
        return {}
    magnitude = isqrt(square)
    return {
        center + digit - seed[0]: (digit, *seed[1:])
        for digit in {magnitude, -magnitude}
        if low <= center + digit - seed[0] <= high
    }


def decode_addresses(addresses, cache, weights, prime):
    for j, e, r in addresses:
        if (j, e, r) not in cache:
            cache[j, e, r] = named_lane(weights[j], prime, e, r)
    bad = [address for address in addresses if cache[address] is None]
    if bad:
        return None, bad
    word = [0] * sum(map(len, weights))
    for address in addresses:
        word[address[0] :: len(weights)] = cache[address]
    assert energy(word) == sum(e for _, e, _ in addresses)
    return tuple(word), []


def accepted_tuples(
    lanes, weights, prime, budget, timeout_ms=30_000, exact=True, radius=0
):
    solver = SolverFor("QF_BV")
    solver.set(timeout=timeout_ms)
    all_terms = [[term for terms in lane.values() for term in terms] for lane in lanes]
    lows = [min(term.low for term in terms) for terms in all_terms]
    high = sum(max(term.high for term in terms) for terms in all_terms)
    low = sum(lows)
    bits = (
        max(high - low + (0 if exact else prime), len(lanes) * budget).bit_length() + 1
    )
    raw = [BitVec(f"score_{i}", bits) for i in range(len(lanes))]
    grades = [BitVec(f"energy_{i}", bits) for i in range(len(lanes))]
    sizes = []
    for scores, grade, value, start in zip(lanes, grades, raw, lows):
        entries = []
        for e, terms in scores.items():
            for term in terms:
                assert term.weight == 1
                a, b = term.low - start, term.high - start
                if term.low == term.high:
                    entries.append(And(grade == e, value == a))
                else:
                    entries.append(
                        And(
                            grade == e,
                            UGE(value, a),
                            ULE(value, b),
                            URem(value - a, term.step) == 0,
                        )
                    )
        sizes.append(len(entries))
        solver.add(Or(*entries))
    # The bit width prevents wrap in the two sums. Only actual integer multiples
    # of the prime in the score range are allowed.
    solver.add(UGE(sum(grades), 1), ULE(sum(grades), budget))
    solver.add(
        Or(
            *(
                sum(raw) == i * prime - low
                for i in range(-((-low) // prime), high // prime + 1)
            )
        )
    )
    residues = [URem(v + start % prime, prime) for v, start in zip(raw, lows)]
    words, cache, failed = set(), {}, set()
    graded_cells = {}
    cell_width = 2 * radius + 1
    center_cap = (isqrt(budget - 1) + 1 + radius) ** 2
    positives = negatives = 0
    while (answer := solver.check()) == sat:
        model = solver.model()
        values = tuple(model[e].as_long() for e in grades)
        scores = tuple(model[v].as_long() for v in raw)
        labels = tuple((s + start) % prime for s, start in zip(scores, lows))
        addresses = tuple((j, e, r) for j, (e, r) in enumerate(zip(values, labels)))
        if radius:
            _, e, r = addresses[0]
            low = (r // cell_width) * cell_width
            high = min(low + cell_width - 1, prime - 1)
            center = (low + high) // 2
            if low not in graded_cells:
                seed = named_cell(weights[0], prime, center_cap, center)
                graded_cells[low] = {
                    grade: cell_grade(seed, grade, low, high, center)
                    for grade in lanes[0]
                }
                solver.add(
                    Or(
                        Not(And(UGE(residues[0], low), ULE(residues[0], high))),
                        *(
                            And(grades[0] == grade, residues[0] == key)
                            for grade, good in graded_cells[low].items()
                            for key in good
                        ),
                    )
                )
            cache[addresses[0]] = graded_cells[low][e].get(r)
        word, bad = decode_addresses(addresses, cache, weights, prime)
        if bad:
            negatives += 1
            assert failed.isdisjoint(bad)
            failed.update(bad)
            for j, e, r in bad:
                if not radius or j != 0:
                    solver.add(Not(And(grades[j] == e, residues[j] == r)))
            continue
        positives += 1
        words.add(word)
        signature = zip(raw, scores) if exact else zip(residues, labels)
        solver.add(
            Or(
                *(v != a for v, a in signature),
                *(e != b for e, b in zip(grades, values)),
            )
        )
    assert answer == unsat, solver.reason_unknown()
    if radius:
        assert all(
            good
            == {
                r: lane_word
                for r in range(low, min(low + cell_width, prime))
                if (lane_word := named_lane(weights[0], prime, e, r)) is not None
            }
            for low, by_grade in graded_cells.items()
            for e, good in by_grade.items()
        )
        print(
            f"Cell radius {radius}, {len(graded_cells)} widened named probes, "
            f"{sum(map(len, graded_cells.values()))} certified grade cells"
        )
        print(f"{negatives} false rounds and {positives} true tuples from batched cuts")
        return words, sizes, positives, negatives, len(graded_cells), failed
    return words, sizes, positives, negatives, len(cache), failed


def address_lists(lanes, prime):
    return [
        sorted(
            {
                (j, e, r % prime)
                for e, terms in lane.items()
                for term in terms
                for r in range(term.low, term.high + 1, term.step)
            }
        )
        for j, lane in enumerate(lanes)
    ]


def finite_exact_join(lanes, weights, prime, budget):
    """Fast reference-size join for short exact terms, charged in full."""
    left_a, left_b, right_a, right_b = address_lists(lanes, prime)
    left_by_label = defaultdict(list)
    pair_visits = len(left_a) * len(left_b) + len(right_a) * len(right_b)
    for a, b in product(left_a, left_b):
        if a[1] + b[1] <= budget:
            left_by_label[(a[2] + b[2]) % prime].append((a, b))
    words, cache = set(), {}
    positives = 0
    for c, d in product(right_a, right_b):
        if c[1] + d[1] > budget:
            continue
        for a, b in left_by_label.get(-(c[2] + d[2]) % prime, ()):
            if 1 <= a[1] + b[1] + c[1] + d[1] <= budget:
                word, bad = decode_addresses((a, b, c, d), cache, weights, prime)
                assert not bad
                positives += 1
                words.add(word)
    print(f"Finite exact join visited {pair_visits} pairs of lane addresses")
    return (
        words,
        [sum(map(len, lane.values())) for lane in lanes],
        positives,
        0,
        len(cache),
        set(),
    )


def one_shadow_audit(lanes, shadow, prime, budget):
    """Independent count of false joint tuples for a lone widened lane."""
    exact = [
        {
            (e, r % prime)
            for e, terms in lane.items()
            for term in terms
            for r in range(term.low, term.high + 1, term.step)
        }
        for lane in lanes
    ]
    false_tuples = 0
    false_addresses = set()
    for other in product(*exact[1:]):
        grade = sum(e for e, _ in other)
        label = -sum(r for _, r in other) % prime
        for e, terms in shadow.items():
            if not 1 <= grade + e <= budget or (e, label) in exact[0]:
                continue
            term = terms[0]
            first = term.low + (label - term.low) % prime
            if any(term.count_at(r) for r in range(first, term.high + 1, prime)):
                false_tuples += 1
                false_addresses.add((0, e, label))
    return false_tuples, false_addresses


def fixture(n, prime, root, blocks, budget, expected, shadow=False):
    weights = tuple(pow(root, j, prime) for j in range(n))
    assert pow(root, n, prime) == prime - 1 and n % blocks == 0
    size = n // blocks
    assert prime * prime >= (9 * budget) ** size
    lane_weights = [
        tuple((w + prime // 2) % prime - prime // 2 for w in weights[j::blocks])
        for j in range(blocks)
    ]
    fitted = [lane_terms(w, budget, 128) for w in lane_weights]
    lanes = [table for table, _ in fitted]
    if shadow:
        coarse = lane_hull(lane_weights[0], budget)
        assert coarse == {
            e: [Term(*support_hull(terms), 1)] for e, terms in lanes[0].items()
        }
        false_tuples, bad_addresses = one_shadow_audit(lanes, coarse, prime, budget)
        lanes[0] = coarse
    if n <= 8:
        result = accepted_tuples(lanes, lane_weights, prime, budget, exact=not shadow)
    else:
        assert not shadow
        result = finite_exact_join(lanes, lane_weights, prime, budget)
    physical, sizes, positives, negatives, lift_calls, failed = result
    assert all(dot(weights, word) % prime == 0 for word in physical)
    if shadow:
        assert negatives and len(failed) == negatives and failed == bad_addresses
        print(
            f"{false_tuples} initial false tuples covered by {len(bad_addresses)} local addresses"
        )
    else:
        assert not negatives
    reference = set(SplitBall(prime, weights, budget).fiber(0, budget)) - {(0,) * n}
    assert physical == reference and expected == (
        min(map(energy, physical)),
        len(physical),
    )
    print(
        f"n={n}, p={prime}, {blocks} lanes, shadow={shadow}, term counts={sizes}, "
        f"{sum(w.imports for _, w in fitted)} local imports"
    )
    print(
        f"{positives} true tuples, {negatives} false rounds, {len(failed)} exclusions, "
        f"{lift_calls} distinct named lane probes, native result={expected}"
    )
    if shadow:
        k = isqrt(prime) // 3 - (isqrt(budget - 1) + 1)
        assert size == 2 and k > 0
        batched = accepted_tuples(
            lanes, lane_weights, prime, budget, exact=False, radius=k
        )
        assert batched[0] == physical and batched[3] < negatives


def main():
    for n, prime, root, strict, expected in (
        (8, 337, 191, 0, (6, 16)),
        (16, 47809, 21588, 1, (8, 32)),
    ):
        weights = tuple(pow(root, j, prime) for j in range(n))
        incumbent = min(map(energy, native_rows(prime, weights)))
        fixture(n, prime, root, 4, incumbent - strict, expected)
        if n == 8:
            fixture(n, prime, root, 4, incumbent - strict, expected, shadow=True)


if __name__ == "__main__":
    main()
