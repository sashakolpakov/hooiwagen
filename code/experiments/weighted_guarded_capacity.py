"""Exact weighted capacity joins without an interval-indexed count table."""

from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, gcd, isqrt
from random import Random

from congruence_dither_anchors import SplitBall, dot, energy
from flint import fmpq_mat
from guarded_carry_extrema import guarded_extrema
from guarded_carry_moments import shift, translation


def signs_at(dimension, pivot, sign):
    left = tuple(
        sign if i == pivot else -1 if i < pivot else 1 for i in range(dimension)
    )
    right = tuple(sign if i == pivot else -left[i] for i in range(dimension))
    return left, right


def exact_words(alphabets, total):
    def visit(i, remaining, prefix):
        if i == len(alphabets):
            if remaining == 0:
                yield prefix
            return
        for digit in alphabets[i]:
            if digit * digit <= remaining:
                yield from visit(i + 1, remaining - digit * digit, prefix + (digit,))

    return visit(0, total, ())


def prefix_powers(count, order):
    sums = []
    for power in range(order + 1):
        lower = sum(comb(power + 1, j) * sums[j] for j in range(power))
        sums.append((count ** (power + 1) - lower) // (power + 1))
    return tuple(sums)


def affine_moments(moments, scale, offset):
    return shift(
        tuple(value * scale**j for j, value in enumerate(moments)),
        translation(offset, len(moments) - 1),
    )


def interval_moments(low, high, order):
    return affine_moments(prefix_powers(high - low + 1, order), 1, low)


def singleton_moments(values, order):
    return tuple(sum(x**j for x in values) for j in range(order + 1))


def signed_moments(left, right, budget, width):
    difference = [a + b - c for a, b, c in zip(left, right, budget, strict=True)]
    return tuple(
        (2 * width + 1) * a + 4 * width * b - 4 * c
        for a, b, c in zip(difference, difference[1:], difference[2:])
    )


def square_mass(moments, polynomial):
    return sum(
        a * b * moments[i + j]
        for i, a in enumerate(polynomial)
        for j, b in enumerate(polynomial)
    )


def polynomial_value(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def first_true(low, high, test):
    end = high + 1
    while low < end:
        middle = (low + end) // 2
        if test(middle):
            end = middle
        else:
            low = middle + 1
    return low


def sign_runs(coefficients, low, high):
    """Sign intervals by recursive integer forward differences."""
    if low > high:
        return []
    polynomial = list(coefficients)
    while len(polynomial) > 1 and not polynomial[-1]:
        polynomial.pop()

    def sign_at(x):
        value = polynomial_value(polynomial, x)
        return (value > 0) - (value < 0)

    if low == high or len(polynomial) == 1:
        return [(low, high, sign_at(low))]
    difference = [
        sum(polynomial[i] * comb(i, j) for i in range(j + 1, len(polynomial)))
        for j in range(len(polynomial) - 1)
    ]
    runs = []
    for left, right, trend in sign_runs(difference, low, high - 1):
        if trend == 0:
            runs.append((left, right, sign_at(left)))
        else:
            zero = first_true(left, right, lambda x, s=trend: s * sign_at(x) >= 0)
            positive = first_true(zero, right, lambda x, s=trend: s * sign_at(x) > 0)
            runs.extend(
                (
                    (left, zero - 1, -trend),
                    (zero, positive - 1, 0),
                    (positive, right, trend),
                )
            )
    runs.append((high, high, sign_at(high)))
    merged = []
    for left, right, sign in runs:
        if left > right:
            continue
        if merged and merged[-1][2] == sign:
            earlier, _, _ = merged.pop()
            left = earlier
        merged.append((left, right, sign))
    return merged


def moment_support(moments, degree, low, high):
    size = degree + 1
    assert all(Fraction(value).denominator == 1 for value in moments)
    gram = fmpq_mat([[int(moments[i + j]) for j in range(size)] for i in range(size)])
    reduced, rank = gram.rref()
    if rank == size:
        inverse = gram.inv()
        polynomial = [Fraction(0)] * (2 * degree + 1)
        polynomial[0] = -1
        for i in range(size):
            for j in range(size):
                value = inverse[i, j]
                polynomial[i + j] += Fraction(int(value.p), int(value.q))
        accepted = {-1, 0}
    else:
        pivots = [next(j for j in range(size) if reduced[i, j]) for i in range(rank)]
        free = next(j for j in range(size) if j not in pivots)
        polynomial = [Fraction(0)] * size
        polynomial[free] = 1
        for i, j in enumerate(pivots):
            value = reduced[i, free]
            polynomial[j] = Fraction(-int(value.p), int(value.q))
        accepted = {0}
    intervals = [
        (a, b) for a, b, sign in sign_runs(polynomial, low, high) if sign in accepted
    ]
    return intervals, polynomial


def choose_linear(signed):
    constant, mixed, square = signed[:3]
    if constant > 0:
        return (1,)
    if square > 0:
        return (0, 1)
    if constant < 0:
        peak = Fraction(mixed, constant)
        for center in (round(peak), peak):
            if square_mass(signed, (-center, 1)) > 0:
                return (-center, 1)
    elif mixed:
        center = Fraction(square - 1, 2 * mixed)
        return (-center, 1)
    return None


def shared_progression(left, right):
    a, u, d = left
    b, v, e = right
    common = gcd(d, e)
    assert d > 0 and e > 0 and (b - a) % common == 0
    reduced = e // common
    displacement = ((b - a) // common) * pow(d // common, -1, reduced) % reduced
    stride = d * reduced
    low, high = max(a, b), min(u, v)
    first = low + (a + d * displacement - low) % stride
    assert first <= high
    return first, (high - first) // stride, stride


def child_hull(raw, offset, digits, grade, modulus, residue, height=0, score=0):
    states, updates, _ = guarded_extrema(raw, digits, grade, modulus, height)
    hull = states[grade, (residue - offset) % modulus, score]
    return (offset + hull.low, offset + hull.high, hull.step), updates


def live_graph(raw, digits, grade, modulus, residue, height, score):
    scale = max(map(abs, raw))
    coarse = [round(Fraction(height * a, scale)) for a in raw]
    start = (0, 0, 0)
    layers = [{start}]
    edges = []
    work = 0
    for coefficient, small, allowed in zip(raw, coarse, digits, strict=True):
        outgoing = {}
        following = set()
        for used, received, coarse_prefix in layers[-1]:
            moves = []
            for digit in allowed:
                if used + digit * digit > grade:
                    continue
                work += 1
                raw_step = coefficient * digit
                next_key = (
                    used + digit * digit,
                    (received + raw_step) % modulus,
                    coarse_prefix + small * digit,
                )
                moves.append((next_key, digit, raw_step))
                following.add(next_key)
            outgoing[used, received, coarse_prefix] = moves
        layers.append(following)
        edges.append(outgoing)

    sink = grade, residue, score
    suffix = [{sink: 0}]
    for i in reversed(range(len(raw))):
        potential = {}
        for key, moves in edges[i].items():
            live = [move for move in moves if move[0] in suffix[-1]]
            edges[i][key] = live
            if live:
                potential[key] = min(w + suffix[-1][head] for head, _, w in live)
        suffix.append(potential)
    suffix.reverse()
    return start, sink, edges, suffix, work


def scaled_tape(
    raw, offset, digits, grade, modulus, residue, hull, shared, order, height=0, score=0
):
    """Use the exact attained root stride before adding the CRT counter."""
    start, sink, edges, potential, graph_work = live_graph(
        raw, digits, grade, modulus, (residue - offset) % modulus, height, score
    )
    first, _, stride = shared
    baseline = offset + potential[0][start]
    division = hull[2]
    assert baseline == hull[0] and division > 0
    common = gcd(stride, division)
    assert (first - baseline) % common == 0
    compressed_modulus = stride // common
    desired = (
        (first - baseline) // common * pow(division // common, -1, compressed_modulus)
    ) % compressed_modulus
    transfer = [{sink: {0: (1,) + (0,) * order}}]
    updates = 0
    for i in reversed(range(len(raw))):
        layer = {}
        for tail, value in potential[i].items():
            out = {}
            reduced = []
            for head, digit, increment in edges[i][tail]:
                cost, remainder = divmod(
                    increment + potential[i + 1][head] - value, division
                )
                assert cost >= 0 and not remainder
                reduced.append((head, digit, cost))
                for rem, moments in transfer[-1][head].items():
                    key = (rem + cost) % compressed_modulus
                    updated = shift(moments, translation(cost, order))
                    old = out.get(key)
                    out[key] = (
                        updated
                        if old is None
                        else tuple(a + b for a, b in zip(old, updated, strict=True))
                    )
                    updates += 1
            edges[i][tail] = reduced
            layer[tail] = out
        transfer.append(layer)
    transfer.reverse()
    return (
        start,
        sink,
        edges,
        transfer,
        baseline,
        division,
        compressed_modulus,
        desired,
        first,
        stride,
        graph_work,
        updates,
    )


def normalized_moments(tape, depth=0, state=None, used=0):
    start, _, _, tables, baseline, division, modulus, desired, first, stride, _, _ = (
        tape
    )
    tail = start if state is None else state
    record = tables[depth][tail].get((desired - used) % modulus)
    if record is None:
        return None
    return affine_moments(
        record,
        Fraction(division, stride),
        Fraction(baseline - first + division * used, stride),
    )


def sample_left(tape, polynomial, rank):
    state, sink, edges, _, baseline, division, _, _, _, _, _, _ = tape
    used = 0
    word = []
    for depth, layer in enumerate(edges):
        for head, digit, value in layer[state]:
            moments = normalized_moments(tape, depth + 1, head, used + value)
            weight = square_mass(moments, polynomial) if moments is not None else 0
            if rank < weight:
                word.append(digit)
                state, used = head, used + value
                break
            rank -= weight
        else:
            raise AssertionError("rank outside attained left source")
    assert state == sink
    return tuple(word), baseline + division * used


def lift_named(tape, raw_target):
    start, sink, edges, _, baseline, division, _, _, _, _, _, _ = tape
    target, remainder = divmod(raw_target - baseline, division)
    if remainder or target < 0:
        return None, 0

    @cache
    def descend(depth, state, remaining):
        if depth == len(edges):
            return () if state == sink and remaining == 0 else None
        for head, digit, loss in edges[depth][state]:
            if loss <= remaining:
                tail = descend(depth + 1, head, remaining - loss)
                if tail is not None:
                    return (digit, *tail)
        return None

    word = descend(0, start, target)
    return word, descend.cache_info().currsize


def huge_interval():
    width = 2**60
    left = interval_moments((3 * width + 4) // 5, width, 2)
    tail = interval_moments((2 * width + 2) // 3, width - 1, 2)
    right = tuple(v + 1 for v in tail)
    hull = interval_moments(0, width, 2)
    assert left[0] + 1 + right[0] < hull[0]
    margin = left[2] + right[2] - hull[2]
    assert margin > 0
    ratio = Fraction(margin, left[2])
    low, high = width // 4, width // 4 + 113
    polynomial = (low * high, -low - high, 1)
    accepted = [(a, b) for a, b, sgn in sign_runs(polynomial, 0, width) if sgn <= 0]
    assert accepted == [(low, low), (low + 1, high - 1), (high, high)]
    print(f"wide toy W={width} certified_weighted_hit={float(ratio):.6f}")


def signed_toy():
    left = singleton_moments((0, 1, 11), 6)
    right = singleton_moments((-20, 1, 2), 6)
    budget = interval_moments(0, 2, 6)
    signed = signed_moments(left, right, budget, 2)
    polynomial = (220, -9, -1)  # (11-z)(z+20)
    margin = square_mass(signed, polynomial)
    assert signed[0] < 0 and margin == 396900
    print(f"signed toy constant_margin={signed[0]} weighted_margin={margin}")


def native_replay():
    # This fixed chart was found in an exploratory scan of an audited fixture.
    n, p, omega, full_grade = 8, 3217, 279, 11
    pivot, sign, multiplier, modulus, residue, target = 0, -1, 2, 7, 0, -3217
    powers = tuple(pow(omega, j, p) for j in range(n))
    raw = tuple((multiplier * x + p // 2) % p - p // 2 for x in powers)
    signs = signs_at(n, pivot, sign)
    grades, fixed, nonzero = (3, 6), (-1, -1), (6, 0)
    alphabets = tuple(
        tuple(
            (pinned,)
            if j == pivot
            else tuple(s * d for d in range(int(j == required), isqrt(grade) + 1))
            for j, s in enumerate(orthant)
        )
        for orthant, pinned, required, grade in zip(
            signs, fixed, nonzero, grades, strict=True
        )
    )
    rows, offsets = (raw, tuple(-a for a in raw)), (0, target)
    hull_results = tuple(
        child_hull(a, off, D, e, modulus, residue)
        for a, off, D, e in zip(rows, offsets, alphabets, grades, strict=True)
    )
    hulls = tuple(hull for hull, _ in hull_results)
    first, width, stride = shared_progression(*hulls)
    assert hulls == ((-1029, -28, 91), (-4613, -833, 7))
    assert (first, width, stride) == (-1029, 2, 91)
    tapes = tuple(
        scaled_tape(a, off, D, e, modulus, residue, hull, (first, width, stride), 4)
        for a, off, D, e, hull in zip(
            rows, offsets, alphabets, grades, hulls, strict=True
        )
    )
    left, right = (normalized_moments(tape) for tape in tapes)
    signed = signed_moments(left, right, interval_moments(0, width, 4), width)
    polynomial = choose_linear(signed)
    assert polynomial == (-11, 1) and signed[0] == -387
    margin = square_mass(signed, polynomial)
    normalizer = square_mass(left, polynomial)
    guarantee = Fraction(margin, (width + 1) ** 2 * normalizer)
    assert (margin, normalizer, guarantee) == (495, 221, Fraction(55, 221))

    rng = Random(0)
    lift_work = 0
    for queries in range(1, 17):
        u, raw_key = sample_left(tapes[0], polynomial, rng.randrange(int(normalizer)))
        v, work = lift_named(tapes[1], raw_key)
        lift_work += work
        if v is not None:
            assert dot(raw, u) == raw_key and target - dot(raw, v) == raw_key
            word = tuple(x + y for x, y in zip(u, v, strict=True))
            assert energy(word) == full_grade and dot(powers, word) % p == 0
            break
    else:
        raise AssertionError("replay did not draw a matching key")

    # Independently audit the capacities and decoded first shell after the search.
    actual = []
    for a, off, D, e in zip(rows, offsets, alphabets, grades, strict=True):
        values = [off + dot(a, w) for w in exact_words(D, e)]
        values = [x for x in values if (x - first) % stride == 0]
        assert len(values) == len(set(values))
        actual.append(set(values))
    assert actual[0] & actual[1] == {raw_key} and all(
        h[0] < raw_key < h[1] for h in hulls
    )
    native = set(SplitBall(p, powers, full_grade).fiber(0, full_grade)) - {(0,) * n}
    assert word in native and min(map(energy, native)) == full_grade
    assert Fraction((raw_key - first) // stride - 11) ** 2 / normalizer == Fraction(
        100, 221
    )
    print(
        f"native p={p} B={full_grade} target={target} key={raw_key} "
        f"constant_margin={signed[0]} weighted_margin={margin} certified_hit={guarantee}"
    )
    print(
        f"  original_digits={word} hull_updates={sum(u for _, u in hull_results)} "
        f"effective_moduli={[t[6] for t in tapes]} graph_steps={[t[-2] for t in tapes]} "
        f"moment_steps={[t[-1] for t in tapes]} named_queries={queries} lift_states={lift_work}"
    )


def native_interval_cut():
    n, p, omega, full_grade = 16, 47809, 21588, 8
    pivot, sign, multiplier, modulus, residue, target = 10, 1, 3, 17, 10, 47809
    powers = tuple(pow(omega, j, p) for j in range(n))
    raw = tuple((multiplier * x + p // 2) % p - p // 2 for x in powers)
    signs = signs_at(n, pivot, sign)
    grades, fixed, nonzero, coarse_scores = (4, 4), (0, 1), (15, 10), (-1, -10)
    alphabets = tuple(
        tuple(
            (pinned,)
            if j == pivot
            else tuple(s * d for d in range(int(j == required), isqrt(grade) + 1))
            for j, s in enumerate(orthant)
        )
        for orthant, pinned, required, grade in zip(
            signs, fixed, nonzero, grades, strict=True
        )
    )
    rows, offsets = (raw, tuple(-a for a in raw)), (0, target)
    choices = tuple(zip(rows, offsets, alphabets, grades, coarse_scores, strict=True))
    hull_results = tuple(
        child_hull(a, off, D, e, modulus, residue, 4, c) for a, off, D, e, c in choices
    )
    hulls = tuple(hull for hull, _ in hull_results)
    first, width, stride = shared_progression(*hulls)
    assert (first, width, stride) == (-4750, 2, 17)
    tapes = tuple(
        scaled_tape(
            a, off, D, e, modulus, residue, hull, (first, width, stride), 6, 4, c
        )
        for (a, off, D, e, c), hull in zip(choices, hulls, strict=True)
    )
    left, right = (normalized_moments(tape) for tape in tapes)
    left_intervals, left_leverage = moment_support(left, 2, 0, width)
    right_intervals, right_leverage = moment_support(right, 2, 0, width)
    assert polynomial_value(left_leverage, 0) + 1 == Fraction(1656554293, 334835442)
    assert polynomial_value(right_leverage, 2) + 1 == Fraction(7348413061, 1482481009)
    common = [
        (max(a, c), min(b, d))
        for a, b in left_intervals
        for c, d in right_intervals
        if max(a, c) <= min(b, d)
    ]
    assert common == [(1, 1)]
    key = first + stride * common[0][0]
    (u, left_work), (v, right_work) = (lift_named(tape, key) for tape in tapes)
    assert u is not None and v is not None
    assert dot(raw, u) == key and target - dot(raw, v) == key
    word = tuple(x + z for x, z in zip(u, v, strict=True))
    assert energy(word) == full_grade and dot(powers, word) % p == 0
    signed = signed_moments(left, right, interval_moments(0, width, 6), width)
    exterior_left = (hulls[0][0] - first) // stride
    exterior_right = (hulls[1][1] - first) // stride
    polynomial = (exterior_left * exterior_right, -exterior_left - exterior_right, 1)
    margin = square_mass(signed, polynomial)
    assert choose_linear(signed) is None and margin == 35583917769
    ratio = Fraction(margin, (width + 1) ** 2 * square_mass(left, polynomial))
    assert ratio == Fraction(3953768641, 7913701825)
    native = set(SplitBall(p, powers, full_grade).fiber(0, full_grade)) - {(0,) * n}
    assert word in native and min(map(energy, native)) == full_grade
    print(
        f"native p={p} B={full_grade} common keys 3->1, key={key}, lift_states={left_work + right_work}"
    )
    print(f"  original_digits={word} quadratic_margin={margin} certified_hit={ratio}")


def native_switch_alias():
    n, prime, root, cap = 16, 47809, 21588, 8
    weights = tuple(pow(root, i, prime) for i in range(n))
    native = {x for x in SplitBall(prime, weights, cap).fiber(0, cap) if any(x)}
    first = min(native, key=lambda x: (energy(x), x))
    support = [i for i, x in enumerate(first) if x]
    assert len(support) == energy(first) == cap
    for scale in range(1, prime):
        row = tuple((scale * w + prime // 2) % prime - prime // 2 for w in weights)
        positive = [i for i in support if row[i] * first[i] < 0]
        negative = [i for i in support if row[i] * first[i] > 0]
        if min(len(positive), len(negative)) >= 2:
            break
    else:
        raise AssertionError("no diagnostic scale with both signs")
    extra = positive[:2] + negative[:2]
    core = [i for i in support if i not in extra][:3]
    languages = [[], []]
    for flips in product((0, 1), repeat=7):
        toggled = {i for i, flip in zip(core + extra, flips, strict=True) if flip}
        word = tuple(-x if i in toggled else x for i, x in enumerate(first))
        assert energy(word) == cap and (dot(row, word) - dot(row, first)) % 2 == 0
        sides = (0, 1) if any(flips[3:]) else (sum(flips[:3]) % 2,)
        for side in sides:
            languages[side].append(word)
    assert [x for x in languages[0] if dot(weights, x) % prime == 0] == [first]
    assert not any(dot(weights, x) % prime == 0 for x in languages[1])

    def summary(words, degree):
        if not words:
            return None
        values = [dot(row, x) for x in words]
        lowest = min(values)
        moments = (
            tuple(
                sum(x[i] * x[j] for x in words)
                for i, j in combinations_with_replacement(range(n), 2)
            )
            if degree == 2
            else ()
        )
        return (
            len(words),
            lowest,
            max(values),
            gcd(*(v - lowest for v in values)),
            tuple(sum(x[i] for x in words) for i in range(n)),
            moments,
        )

    assert summary(languages[0], 2) == summary(languages[1], 2)
    for site, digit in product(range(n), (-1, 0, 1)):
        left, right = ([x for x in words if x[site] == digit] for words in languages)
        assert summary(left, 1) == summary(right, 1)
    print(
        f"native switch alias p={prime} guard=2 paths={list(map(len, languages))} "
        f"identical quadratic root and all {3 * n} one-pin linear summaries"
    )


if __name__ == "__main__":
    huge_interval()
    signed_toy()
    native_replay()
    native_interval_cut()
    native_switch_alias()
