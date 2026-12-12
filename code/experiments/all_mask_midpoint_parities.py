"""Acquire every readable binary mask on an input-selected midpoint chart."""

from functools import cache
from itertools import product
from math import isqrt

from aggregate_midpoint_window import (
    CAP,
    GRADE,
    PERIOD,
    ROW,
    SCORE_ROW,
    START,
    N,
    P,
    advance,
    evaluations,
    field_point,
    is_terminal,
    make_arms,
    select,
)
from canonical_midpoint_pair_join import allocation_parameters, sign
from congruence_dither_anchors import ball, dot, energy, native_rows, subtract
from flint import fq_default_ctx, nmod_mat
from midpoint_rounding_concentration import signed_rotations

DIGIT_BOUND = isqrt(GRADE)
BITS = (2 * DIGIT_BOUND).bit_length()
DIMENSION = N * BITS


def compile_marks(arms, point, ctx, score, raw, known_zero):
    @cache
    def power(exponent):
        return point**exponent

    marks = [ctx(0) for _ in range(DIMENSION)]
    zeros = {key: ctx(0) for key in known_zero}
    tests = 0
    width = 0
    for cutoff, limit, edges in arms:
        layers = [{START: ctx(1)}]
        for site in edges:
            following = {}
            for state, payload in layers[-1].items():
                for edge in site:
                    tests += 1
                    step = advance(state, edge, cutoff, limit)
                    if step is not None:
                        next_state, carry = step
                        following[next_state] = following.get(
                            next_state, ctx(0)
                        ) + payload * power(carry)
            layers.append(following)
            width = max(width, len(following))

        suffix = {}
        for state, payload in layers[-1].items():
            if not is_terminal(state, cutoff, limit) or state[5] != raw:
                continue
            key = state[4], state[6]
            if key in zeros:
                zeros[key] += payload
            if state[4] == score:
                suffix[state] = ctx(1)

        for i in reversed(range(N)):
            previous = {}
            for state, prefix in layers[i].items():
                total = ctx(0)
                for edge in edges[i]:
                    tests += 1
                    step = advance(state, edge, cutoff, limit)
                    if step is None or step[0] not in suffix:
                        continue
                    tail = power(step[1]) * suffix[step[0]]
                    total += tail
                    payload = prefix * tail
                    code = edge[0] + DIGIT_BOUND
                    for bit in range(BITS):
                        if code & (1 << bit):
                            marks[i * BITS + bit] += payload
                if total:
                    previous[state] = total
            suffix = previous
    return marks, list(zeros.values()), tests, width


def bit_equations(marks, nuisance, target, depth):
    polynomials = [entry.to_list() for entry in (*marks, *nuisance, target)]
    matrix = nmod_mat(
        [
            [int(poly[i]) if i < len(poly) else 0 for poly in polynomials]
            for i in range(depth)
        ],
        2,
    )
    kernel, dimension = matrix.nullspace()
    return [
        [
            *[int(kernel[i, j]) for i in range(DIMENSION)],
            int(kernel[len(polynomials) - 1, j]),
        ]
        for j in range(dimension)
        if any(kernel[i, j] for i in range(DIMENSION))
    ]


def decode(equations):
    system, rank = nmod_mat(equations, 2).rref()
    pivots = [next(j for j in range(DIMENSION) if system[i, j]) for i in range(rank)]
    free = [j for j in range(DIMENSION) if j not in pivots]
    for assignment in product((0, 1), repeat=len(free)):
        code = [0] * DIMENSION
        for j, value in zip(free, assignment):
            code[j] = value
        for i, j in enumerate(pivots):
            code[j] = (
                int(system[i, DIMENSION])
                - sum(int(system[i, k]) * code[k] for k in free)
            ) % 2
        yield tuple(
            sum(code[i + j] << j for j in range(BITS)) - DIGIT_BOUND
            for i in range(0, DIMENSION, BITS)
        )


def in_chart(guide, score, target, word):
    if (
        any(abs(digit) > DIGIT_BOUND for digit in word)
        or energy(word) != GRADE
        or dot(SCORE_ROW, word) != score
        or dot(ROW, word) != target
    ):
        return False
    base, limit = allocation_parameters(guide, CAP)
    savings = sorted(
        (2 * sign(g) * digit - abs(g) for g, digit in zip(guide, word) if g % 2),
        reverse=True,
    )
    return (
        energy(subtract(base, word)) - sum(max(0, saving) for saving in savings[:limit])
        <= CAP
    )


def main():
    rows = native_rows(P, ROW)
    guide = min(
        g for row in rows if energy(row) == GRADE + 1 for g in signed_rotations(row)
    )
    arms = tuple(make_arms(guide))
    target = P
    ctx, point, degree, diameter = field_point()
    output, earlier_tests, _ = evaluations(arms, ctx, point)
    score, _, _, _, before, _, _ = select(output, target, point, degree)
    assert score == 0
    assert all(not lo <= target <= hi for _, _, lo, hi in before.values())

    degree = max(diameter + 1, DIMENSION + len(before) + 16)
    binary = fq_default_ctx(2, degree, "z")
    root = binary.gen()
    marks, nuisance, tests, width = compile_marks(
        arms, root, binary, score, target % PERIOD, before
    )
    target_atom = root ** (target // PERIOD)
    equations = bit_equations(marks, nuisance, target_atom, degree)
    baseline = bit_equations(marks, (), target_atom, degree)
    rank = nmod_mat(equations, 2).rank()
    baseline_rank = nmod_mat(baseline, 2).rank()
    codes = list(decode(equations))
    found = {word for word in codes if in_chart(guide, score, target, word)}
    reference = {
        word for _, word in ball(N, GRADE) if in_chart(guide, score, target, word)
    }
    assert (rank, baseline_rank, len(codes)) == (20, 16, 16)
    assert found == reference == {(-1, 0, -1, 0, 0, -1, -1, 0)}
    print(
        f"input-selected score {score}, raw target {target}, {len(before)} zero atoms"
    )
    print(f"prior aggregate transfer: {earlier_tests} arc tests")
    print(
        f"binary prefix/suffix: {tests} arc tests, peak {width}, extension degree {degree}"
    )
    print(
        f"{rank}/{DIMENSION} independent masks, compared with {baseline_rank} without nuisance"
    )
    print(f"{len(codes)} affine code candidates, found {found}")


if __name__ == "__main__":
    main()
