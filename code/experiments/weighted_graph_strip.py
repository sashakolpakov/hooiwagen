"""Exact scalar strip/CVP replay with independent original-coordinate searches.

Uses only the standard library. The strip solver uses pure-dyadic affine
CVP with the weighted repeated-root recursion. Original-coordinate finite
oracles separately check dense and nonunit examples and primitive flags.
Run: python3 experiments/weighted_graph_strip.py
"""

from fractions import Fraction
from math import isqrt
import json


def norm(vector):
    return sum(value * value for value in vector)


def conv(left, right):
    size = len(left)
    result = [0] * size
    for i, first in enumerate(left):
        for j, second in enumerate(right):
            result[(i + j) % size] += first * second * (
                1 if i + j < size else -1
            )
    return tuple(result)


def ball(size, bound, prefix=()):
    if not size:
        yield prefix
        return
    for value in range(-isqrt(bound), isqrt(bound) + 1):
        yield from ball(size - 1, bound - value * value, prefix + (value,))


def divide_pi(vector):
    # (1-X)(1+X+...+X^(n-1))=2 in the negacyclic ring.
    numerator = conv((1,) * len(vector), vector)
    if any(value % 2 for value in numerator):
        return None
    return tuple(value // 2 for value in numerator)


def divide_pi_power(vector, exponent):
    for _ in range(exponent):
        vector = divide_pi(vector)
        if vector is None:
            return None
    return vector


def unit_inverse(vector, modulus):
    size = len(vector)
    assert modulus >= 2 and modulus & (modulus - 1) == 0
    assert sum(vector) % 2 == 1
    one = (1,) + (0,) * (size - 1)
    result, base, exponent = one, vector, size - 1
    while exponent:
        if exponent % 2:
            result = tuple(value % 2 for value in conv(result, base))
        base = tuple(value % 2 for value in conv(base, base))
        exponent //= 2
    current = 2
    while current < modulus:
        current = min(current * current, modulus)
        correction = tuple(
            2 * unit - value for unit, value in zip(one, conv(vector, result))
        )
        result = tuple(value % current for value in conv(result, correction))
    assert tuple(value % modulus for value in conv(vector, result)) == one
    return result


def affine_solution(polynomial, target, h, parity=None):
    """Solve P*u=target modulo h, or h*pi plus a prescribed u parity."""
    size = len(polynomial)
    exponent = size * (h.bit_length() - 1) + (parity is not None)
    valuation, unit = 0, polynomial
    while valuation < exponent:
        quotient = divide_pi(unit)
        if quotient is None:
            break
        unit = quotient
        valuation += 1
    quotient = divide_pi_power(target, valuation)
    if quotient is None:
        return None
    kernel_exponent = exponent - valuation
    if kernel_exponent:
        modulus = 1 << ((kernel_exponent + size - 1) // size)
        inverse = unit_inverse(unit, modulus)
        offset = tuple(value % modulus for value in conv(inverse, quotient))
    else:
        offset = (0,) * size
    if parity is not None:
        if kernel_exponent and sum(offset) % 2 != parity:
            return None
        if not kernel_exponent:
            offset = (parity,) + (0,) * (size - 1)
            kernel_exponent = 1
    remainder = tuple(
        value - wanted for value, wanted in zip(conv(polynomial, offset), target)
    )
    assert divide_pi_power(remainder, exponent) is not None
    assert parity is None or sum(offset) % 2 == parity
    return offset, kernel_exponent


def decode_bits(costs, exponent):
    """Exact minimum-cost word divisible by (1+X)^exponent modulo two."""
    if len(costs) == 1:
        assert exponent == 0
        return (min(range(2), key=lambda bit: (costs[0][bit], bit)),)
    half = len(costs) // 2
    paired_costs, choices = [], []
    for index in range(half):
        pair_options = []
        for bit in range(2):
            candidates = (
                ((left, left ^ bit) for left in range(2))
                if exponent < half else ((bit, bit),)
            )
            pair = min(
                candidates,
                key=lambda pair: (
                    costs[index][pair[0]] + costs[index + half][pair[1]], pair
                ),
            )
            pair_options.append(pair)
        choices.append(pair_options)
        paired_costs.append(tuple(
            costs[index][left] + costs[index + half][right]
            for left, right in pair_options
        ))
    child_bits = decode_bits(paired_costs, exponent % half)
    pairs = [choices[index][bit] for index, bit in enumerate(child_bits)]
    return tuple(pair[0] for pair in pairs) + tuple(pair[1] for pair in pairs)


def pure_ideal_cvp(offset, exponent):
    size = len(offset)
    scale = 1 << (exponent // size)
    costs, lifts = [], []
    for value in offset:
        target = Fraction(-value, scale)
        choices = []
        for bit in range(2):
            rounded = (target - bit) / 2 + Fraction(1, 2)
            integer = bit + 2 * (rounded.numerator // rounded.denominator)
            choices.append(integer)
        lifts.append(choices)
        costs.append(tuple((integer - target) ** 2 for integer in choices))
    bits = decode_bits(costs, exponent % size)
    result = tuple(
        value + scale * choices[bit]
        for value, choices, bit in zip(offset, lifts, bits)
    )
    assert divide_pi_power(
        tuple(value - old for value, old in zip(result, offset)), exponent
    ) is not None
    return result


def kernel_minimum(polynomial, h):
    size = len(polynomial)
    _, exponent = affine_solution(polynomial, (0,) * size, h)
    scale, residual = 1 << (exponent // size), exponent % size
    choices = (
        vector for vector in ball(size, 4)
        if any(vector) and divide_pi_power(vector, residual) is not None
    )
    shortest = min(choices, key=lambda vector: (norm(vector), vector))
    witness = tuple(scale * value for value in shortest)
    return norm(witness), witness


def graph_witness(polynomial, M, Q, u, w):
    a = M // 2
    x = tuple(first - a * second for first, second in zip(u, w))
    e = tuple(first + a * second for first, second in zip(u, w))
    hx = tuple(
        first + M * second for first, second in zip(x, conv(polynomial, x))
    )
    assert all((first - second) % Q == 0 for first, second in zip(e, hx))
    z = tuple((first - second) // Q for first, second in zip(e, hx))
    assert norm(x) + norm(e) == 2 * (norm(u) + a * a * norm(w))
    return dict(x=x, e=e, z=z, flags=(sum(x) % 2, sum(z) % 2))


def solve_strip(polynomial, M, Q, threshold=None, flags=None):
    size, a, h = len(polynomial), M // 2, Q // M
    assert size >= 1 and size & (size - 1) == 0
    assert M >= 4 and M & (M - 1) == 0
    assert Q >= M and Q & (Q - 1) == 0
    g, hole = kernel_minimum(polynomial, h)
    if flags is None:
        best = 2 * g
        witness = graph_witness(polynomial, M, Q, hole, (0,) * size)
        cap = (g - 1) // (a * a)
    else:
        assert flags != (0, 0) and threshold < 4 * g
        best, witness = None, None
        cap = threshold // (2 * a * a)
    candidates = feasible = 0
    for w in ball(size, cap):
        if flags is None and not any(w):
            continue
        candidates += 1
        target = tuple(
            first + a * second for first, second in zip(w, conv(polynomial, w))
        )
        parity = None
        if flags is not None:
            target = (target[0] - h * flags[1],) + target[1:]
            parity = (flags[0] + a * sum(w)) % 2
        affine = affine_solution(polynomial, target, h, parity)
        if affine is None:
            continue
        feasible += 1
        u = pure_ideal_cvp(*affine)
        energy = 2 * (norm(u) + a * a * norm(w))
        if flags is not None and energy > threshold:
            continue
        if best is None or energy < best:
            best, witness = energy, graph_witness(polynomial, M, Q, u, w)
    assert witness is None or flags is None or witness["flags"] == flags
    return dict(minimum=best, witness=witness, kernel_hole_minimum=g,
                marker_cap=cap, marker_candidates=candidates,
                feasible_affinities=feasible)


def original_oracle(polynomial, M, Q, bound):
    """Complete bounded search in physical (x,e), without the strip variables."""
    size = len(polynomial)
    minima, examined = {}, 0

    def residue_ball(residues, remaining, prefix=()):
        if not residues:
            yield prefix
            return
        radius, residue = isqrt(remaining), residues[0]
        lower = -((radius + residue) // Q)
        upper = (radius - residue) // Q
        for quotient in range(lower, upper + 1):
            value = residue + Q * quotient
            yield from residue_ball(
                residues[1:], remaining - value * value, prefix + (value,)
            )

    for x in ball(size, bound):
        examined += 1
        hx = tuple(
            first + M * second for first, second in zip(x, conv(polynomial, x))
        )
        residues = tuple(value % Q for value in hx)
        for e in residue_ball(residues, bound - norm(x)):
            if not any(x + e):
                continue
            z = tuple((first - second) // Q for first, second in zip(e, hx))
            flags = (sum(x) % 2, sum(z) % 2)
            energy = norm(x) + norm(e)
            minima[flags] = min(minima.get(flags, bound + 1), energy)
    return minima, examined


def main():
    M, Q, size = 4, 16, 4
    dense_source = (-M // 2,) + (1,) * (size - 1)
    dense = unit_inverse(dense_source, Q // M)
    assert all(value % 2 == int(index != 0)
               for index, value in enumerate(dense))
    records = []
    dense_oracle = None
    for name, polynomial in (
        ("dense_square_scale", dense),
        ("nonunit_pi", (1, -1, 0, 0)),
        ("nonunit_two", (2, 0, 0, 0)),
    ):
        result = solve_strip(polynomial, M, Q)
        oracle, examined = original_oracle(
            polynomial, M, Q, 2 * result["kernel_hole_minimum"]
        )
        assert result["minimum"] == min(oracle.values())
        records.append(dict(name=name, P=polynomial, original_x_examined=examined,
                            **result))
        if name == "dense_square_scale":
            dense_oracle = oracle
            assert result["minimum"] == 2 * ((M // 2) ** 2 + size - 1) == 14
    flags = records[0]["witness"]["flags"]
    assert flags != (0, 0)
    assert dense_oracle[(0, 0)] == 20 > 14
    primitive = []
    for threshold in (13, 14):
        result = solve_strip(dense, M, Q, threshold, flags)
        expected = dense_oracle[flags] if dense_oracle[flags] <= threshold else None
        assert result["minimum"] == expected
        primitive.append(dict(B=threshold, delta=flags,
                              independent_kernel_minimum=20, **result))
    # h=1 still requires both flags, even though the ordinary graph
    # congruence in strip coordinates is vacuous.
    boundary = []
    for flags in ((1, 0), (1, 1)):
        result = solve_strip((1, -1), 4, 4, 2, flags)
        oracle, _ = original_oracle((1, -1), 4, 4, 2)
        assert (0, 0) not in oracle
        assert result["minimum"] == oracle.get(flags)
        boundary.append(dict(h=1, B=2, delta=flags, **result))
    print(json.dumps(dict(all_checks_passed=True, global_cases=records,
                          primitive_thresholds=primitive, h_one_cases=boundary),
                     indent=2))


if __name__ == "__main__":
    main()
