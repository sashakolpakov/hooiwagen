"""Select a smaller native window from a partial exact signed aggregate."""

from functools import cache
from itertools import product
from math import isqrt
from random import SystemRandom

from canonical_midpoint_pair_join import allocation_parameters, sign
from congruence_dither_anchors import ball, dot, energy, native_rows, subtract
from flint import fq_default_ctx, nmod_mat
from midpoint_rounding_concentration import signed_rotations

N, P, OMEGA = 8, 97, 8
GRADE, CAP = 4, 2
PERIOD, TAG, FIELD = 5, 7, 65537
SCORE_ROW = (0, -2, -2, 2, 0, 1, 1, 2)
TAG_ROW = (2, 1, 5, 1, 2, 3, 0, 1)
ROW = tuple((pow(OMEGA, i, P) + P // 2) % P - P // 2 for i in range(N))


def make_arms(guide):
    base, limit = allocation_parameters(guide, CAP)
    assert limit > 0
    alphabet = range(-isqrt(GRADE), isqrt(GRADE) + 1)
    local = [
        [(f, (u - f) ** 2, 2 * sign(g) * f - abs(g) if g % 2 else 0) for f in alphabet]
        for u, g in zip(base, guide)
    ]
    cutoffs = {0}
    cutoffs.update(saving for site in local for _, _, saving in site if saving > 0)
    for cutoff in sorted(cutoffs):
        edges = []
        for i, site in enumerate(local):
            edges.append(
                [
                    (
                        f,
                        cost - max(0, saving - cutoff),
                        int(saving > cutoff),
                        int(cutoff > 0 and saving >= cutoff),
                        ROW[i] * f,
                        SCORE_ROW[i] * f,
                        TAG_ROW[i] * f,
                    )
                    for f, cost, saving in site
                ]
            )
        yield cutoff, limit, tuple(edges)


START = (0, 0, 0, 0, 0, 0, 0)


def advance(state, edge, cutoff, limit):
    spent, cost, strict, weak, score, raw, label = state
    digit, dy, ds, dw, dr, dt, dl = edge
    spent += digit * digit
    cost += dy
    strict += ds
    if spent > GRADE or cost > CAP + limit * cutoff or strict >= limit:
        return None
    carry, raw = divmod(raw + dr, PERIOD)
    return (
        (
            spent,
            cost,
            strict,
            min(limit, weak + dw),
            score + dt,
            raw,
            (label + dl) % TAG,
        ),
        carry,
    )


def is_terminal(state, cutoff, limit):
    return state[0] == GRADE and (not cutoff or state[3] == limit)


def field_point():
    bound = GRADE * max(map(abs, ROW))
    score_bound = GRADE * max(map(abs, SCORE_ROW))
    exponent_width = 2 * bound // PERIOD + 2
    columns = (2 * score_bound + 1) * TAG + 2 * (bound // P) + 2
    degree = columns + 4 + (exponent_width.bit_length() + 15) // 16
    ctx = fq_default_ctx(FIELD, degree, "z")
    if degree > exponent_width:
        # In this fixture the generator's minimal-polynomial degree certifies
        # injectivity outright. Larger raw ranges only need a random point.
        return ctx, ctx.gen(), degree, exponent_width
    rng = SystemRandom()
    while True:
        value = ctx([rng.randrange(FIELD) for _ in range(degree)])
        if value:
            return ctx, value, degree, exponent_width


def add(table, key, value, count, lo, hi):
    if key in table:
        old, size, low, high = table[key]
        table[key] = (old + value, size + count, min(low, lo), max(high, hi))
    else:
        table[key] = (value, count, lo, hi)


def evaluations(arms, ctx, root):
    @cache
    def power(e):
        return root**e

    output = {}
    tests = 0
    width = 0
    for cutoff, limit, edges in arms:
        layer = {START: (ctx(1), 1, 0, 0)}
        for site in edges:
            following = {}
            for state, (value, count, lo, hi) in layer.items():
                for edge in site:
                    tests += 1
                    step = advance(state, edge, cutoff, limit)
                    if step is None:
                        continue
                    next_state, carry = step
                    shift = edge[4]
                    add(
                        following,
                        next_state,
                        value * power(carry),
                        count,
                        lo + shift,
                        hi + shift,
                    )
            layer = following
            width = max(width, len(layer))
        for state, data in layer.items():
            if is_terminal(state, cutoff, limit):
                add(output, state[4:], *data)
    return output, tests, width


def relations(current, zero_columns, target, degree):
    columns = [entry[0].to_list() for entry in (*current, *zero_columns)]
    columns.append(target.to_list())
    matrix = nmod_mat(
        [
            [int(col[i]) if i < len(col) else 0 for col in columns]
            for i in range(degree)
        ],
        FIELD,
    )
    kernel, dimension = matrix.nullspace()
    for j in range(dimension):
        row = [int(kernel[i, j]) for i in range(len(columns))]
        yield tuple((x + FIELD // 2) % FIELD - FIELD // 2 for x in row)


def select(output, target, root, degree):
    before = {}
    tested = 0
    for score in sorted({s for s, raw, _ in output if raw == target % PERIOD}):
        tested += 1
        current = {
            label: values
            for (s, raw, label), values in output.items()
            if s == score and raw == target % PERIOD
        }
        keys = sorted(current)
        values = [current[label] for label in keys]
        delta = root ** (target // PERIOD)
        known_zero = [before[tag] for tag in sorted(before)]
        for row in relations(values, known_zero, delta, degree):
            weights = row[: len(keys)]
            error_bound = sum(abs(w) * data[1] for w, data in zip(weights, values))
            signed_reading = -row[-1]
            if not signed_reading or 2 * error_bound >= FIELD:
                continue
            chosen = [
                label for label, w in zip(keys, weights) if w * signed_reading > 0
            ]
            if sum(current[label][1] for label in chosen) == sum(d[1] for d in values):
                continue
            return (
                score,
                chosen,
                dict(zip(keys, weights)),
                row[len(keys) : -1],
                before,
                current,
                tested,
            )
        for label, value in current.items():
            if not value[2] <= target <= value[3]:
                before[score, label] = value
    raise AssertionError("No smaller aggregate-certified window")


def window_words(arms, score, target, labels):
    visits = 0

    def one_arm(cutoff, limit, edges):
        @cache
        def good(i, state):
            nonlocal visits
            visits += 1
            if i == N:
                return (
                    is_terminal(state, cutoff, limit)
                    and state[4] == score
                    and state[5] == target % PERIOD
                    and state[6] in labels
                )
            for edge in edges[i]:
                step = advance(state, edge, cutoff, limit)
                if step is not None and good(i + 1, step[0]):
                    return True
            return False

        def collect(i, state, prefix):
            if i == N:
                yield prefix
                return
            for edge in edges[i]:
                step = advance(state, edge, cutoff, limit)
                if step is not None and good(i + 1, step[0]):
                    yield from collect(i + 1, step[0], (*prefix, edge[0]))

        if good(0, START):
            yield from collect(0, START, ())

    for arm in arms:
        yield from one_arm(*arm)
    print(f"selected window checked {visits} prefix completion states")


def audit(guide, target, score, labels, recovered):
    choices = [range(g // 2, (g + 1) // 2 + 1) for g in guide]
    anchors = [x for x in product(*choices) if energy(x) <= CAP]
    ambient = set()
    minima = set()
    for grade, f in ball(N, GRADE):
        raw = dot(ROW, f)
        if grade and raw % P == 0:
            assert grade == GRADE
            minima.add(f)
        if (
            grade == GRADE
            and dot(SCORE_ROW, f) == score
            and raw % PERIOD == target % PERIOD
            and any(energy(subtract(x, f)) <= CAP for x in anchors)
        ):
            ambient.add(f)
    assert len(minima) == 16 and len(ambient) == 14
    assert recovered == {f for f in ambient if dot(TAG_ROW, f) % TAG in labels}
    return {f for f in recovered if dot(ROW, f) == target}


def main():
    assert pow(OMEGA, N, P) == P - 1
    rows = native_rows(P, ROW)
    guide = min(
        g for row in rows if energy(row) == GRADE + 1 for g in signed_rotations(row)
    )
    assert guide == (-1, 0, -1, 1, 0, 0, 1, -1)
    assert dot(ROW, guide) % P == 0
    arms = tuple(make_arms(guide))
    ctx, point, degree, exponent_width = field_point()
    output, tests, width = evaluations(arms, ctx, point)
    target = P
    score, labels, weights, proof, before, current, tried = select(
        output, target, point, degree
    )
    keys = sorted(current)
    values = [current[label] for label in keys]
    assert not list(relations(values, (), point ** (target // PERIOD), degree))
    assert score == 0 and labels == [4] and sum(value[1] for value in values) == 14
    genuine_relations = [
        row[: len(keys)]
        for row in relations(
            values, list(before.values()), point ** (target // PERIOD), degree
        )
        if any(row[: len(keys)])
    ]
    assert genuine_relations and all(
        sum(w != 0 for w in row) == 2 for row in genuine_relations
    )
    retained = set(window_words(arms, score, target, labels))
    assert len(retained) == 2
    verified = {f for f in retained if dot(ROW, f) == target and energy(f) == GRADE}
    assert (
        verified == audit(guide, target, score, labels, retained) and len(verified) == 1
    )
    print(f"p={P}, guide={guide}, trial grade={GRADE}, named raw target={target}")
    print(
        f"p-free eval: {tests} arc tests, peak {width}, extension degree={degree}, raw span≤{exponent_width}"
    )
    print(
        f"{tried} score tests, {len(before)} certified nuisance atoms before score {score}"
    )
    proof_terms = [(key, w) for key, w in zip(sorted(before), proof) if w]
    print(
        f"learned mark={weights}, nuisance terms={proof_terms}, selected tag={labels}"
    )
    print(
        f"only {len(retained)}/14 physical records checked at the original prime; found {verified}"
    )


if __name__ == "__main__":
    main()
