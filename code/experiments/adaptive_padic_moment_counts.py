"""Exact p-adic score counts from integer moments. Standard library only."""

from functools import cache
from itertools import product
from math import comb


def valuation(value, prime):
    if value == 0:
        raise ValueError("zero has no finite valuation")
    value = abs(value)
    depth = 0
    while value % prime == 0:
        value //= prime
        depth += 1
    return depth


def precision_above(bound, prime):
    precision, modulus = 0, 1
    while modulus <= bound:
        precision += 1
        modulus *= prime
    return max(precision, 1)


def poly_mul(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] += x * y
    return result


def selector(depths, prime, precision):
    if not depths:
        return [1], 1, 0
    powers = [1] * len(depths)
    for i in reversed(range(len(depths))):
        powers[i] += (prime - 1) * sum(
            (depths[j] - depths[i]) * powers[j]
            for j in range(i + 1, len(depths))
        )
    num, den = [1], 1
    for depth, power in zip(depths, powers):
        for unit_digit in range(1, prime):
            root = unit_digit * prime ** depth
            for _ in range(power):
                num = poly_mul(num, [root, -1])
            den *= root ** power

    top = 2 * precision - 1
    result = [0] * ((len(num) - 1) * top + 1)
    num_power = [1]
    for degree in range(1, top + 1):
        num_power = poly_mul(num_power, num)
        if degree >= precision:
            weight = ((-1) ** (degree - precision) * comb(top, degree)
                      * comb(degree - 1, precision - 1) * den ** (top - degree))
            for index, coefficient in enumerate(num_power):
                result[index] += weight * coefficient
    return result, den ** top, len(num) - 1


def read_sums(moment_source, depths, prime, precision, order, scale, *, signed):
    poly, denominator, base_degree = selector(depths, prime, precision)
    requested = len(poly) - 1 + order
    raw = moment_source(requested, scale)
    prime_power = prime ** valuation(denominator, prime)
    modulus = prime ** precision
    inv_unit = pow(denominator // prime_power, -1, modulus)
    sums = []
    for j in range(order + 1):
        value = sum(c * raw[i + j] for i, c in enumerate(poly))
        quotient, remainder = divmod(value, prime_power)
        assert remainder == 0
        residue = (quotient * inv_unit) % modulus
        if signed and 2 * residue > modulus:
            residue -= modulus
        sums.append(residue)
    return sums, requested, base_degree


def least_depth(moments, prime):
    if moments[2] == 0:
        return None
    return min(valuation(m, prime) // j
               for j, m in enumerate(moments[1:], start=1) if m)


def learn(moment_source, prime, score_bound, congruence_depth=None):
    n = moment_source(0, 1)[0]
    kappa = precision_above(n, prime)
    order = max(2, (prime - 1) * (2 * kappa - 1))
    initial = moment_source(order, 1)
    first = least_depth(initial, prime)
    if first is None or (congruence_depth is not None and first >= congruence_depth):
        return 1, [], n, (kappa, order, kappa, order, 0)

    scale = prime ** first
    relative_bound = max(1, score_bound // scale)
    precision = precision_above(2 * n * relative_bound ** order, prime)
    depths, base_degree, max_order = [], 0, order
    remaining = [raw // scale ** j for j, raw in enumerate(initial)]
    while True:
        depth = least_depth(remaining, prime)
        if depth is None or (congruence_depth is not None
                             and first + depth >= congruence_depth):
            break
        assert not depths or depth > depths[-1]
        depths.append(depth)
        remaining, requested, base_degree = read_sums(
            moment_source, depths, prime, precision, order, scale, signed=True
        )
        max_order = max(max_order, requested)
    return scale, depths, remaining[0], (kappa, order, precision, max_order, base_degree)


def binary_graph(prefix=None, energy=None):
    """Integer moment DP for Y=2^73[(e0-u0)+4(e1-u1)], u nonzero."""
    @cache
    def moments(order, scale):
        common, rem = divmod(2 ** 73, scale)
        assert rem == 0
        rows = [(True, -1), (True, -4), (False, 1), (False, 4)]
        states = {(False, 0): [1] + [0] * order}
        binoms = [[comb(j, i) for i in range(j + 1)] for j in range(order + 1)]
        for site, (is_free, weight) in enumerate(rows):
            next_states = {}
            digits = [prefix] if site == 0 and prefix is not None else [0, 1]
            powers = [1]
            for j in range(order):
                powers.append(powers[-1] * common * weight)
            for (nonzero, used), current in states.items():
                for digit in digits:
                    key = (bool(nonzero or (is_free and digit)), used + digit)
                    if energy is not None and key[1] > energy:
                        continue
                    dest = next_states.setdefault(key, [0] * (order + 1))
                    for j in range(order + 1):
                        if digit:
                            dest[j] += sum(binoms[j][i] * current[i] * powers[j - i]
                                           for i in range(j + 1))
                        else:
                            dest[j] += current[j]
            states = next_states
        selected = [values for (nonzero, used), values in states.items()
                    if nonzero and (energy is None or used == energy)]
        return [sum(values[j] for values in selected) for j in range(order + 1)]
    return moments


def graph_replay():
    scale_unit = 2 ** 73
    source = binary_graph()
    scale, depths, count, audit = learn(source, 2, 5 * scale_unit)
    assert (scale, depths, count, audit) == (scale_unit, [0, 2], 3, (4, 7, 21, 171, 4))
    print(f"graph: rejected absolute depths {[73 + d for d in depths]}, zero count {count}")
    kappa, order, precision, max_order, base_degree = audit
    print(f"kappa={kappa}, discovery order={order}, signed precision={precision} bits, "
          f"indicator base degree={base_degree}, max raw order={max_order}")
    physical = []
    for energy in [None, 1, 2]:
        for prefix in [0, 1]:
            values, requested, _ = read_sums(
                binary_graph(prefix, energy), depths, 2, kappa, 0, scale, signed=False
            )
            measured = sum((u0 or u1) and (u0 == e0 and u1 == e1) and u0 == prefix
                           and (energy is None or u0 + u1 + e0 + e1 == energy)
                           for u0, u1, e0, e1 in product(range(2), repeat=4))
            assert values == [measured] and requested == 28
            physical.append(values[0])
    assert physical == [1, 2, 0, 0, 1, 1]
    print(f"prefix counts (unrestricted, energy 1, energy 2): {physical}; raw order 28")
    checks = []
    for depth in (0, 73, 74, 75, 76, 81):
        _, _, found, _ = learn(source, 2, 5 * scale_unit, depth)
        direct = sum(bool(u0 or u1) and scale_unit * (e0-u0+4*(e1-u1)) % 2**depth == 0
                     for u0, u1, e0, e1 in product(range(2), repeat=4))
        assert found == direct
        checks.append(found)
    print(f"congruence counts at depths 0,73,74,75,76,81: {checks}")


def ternary_replay():
    values = [0, 0, -1, -1, -1, 1, 1, 1, 9, -9]
    @cache
    def moments(order, scale):
        assert all(value % scale == 0 for value in values)
        return [sum((value // scale) ** j for value in values) for j in range(order + 1)]
    _, rejected, count, audit = learn(moments, 3, 9)
    assert (rejected, count) == ([0, 2], 2)
    assert moments(2, 1)[1] == 0
    print(f"ternary cancellation: rejected {rejected}, zero count {count}, "
          f"max raw order {audit[3]}, precision {audit[2]} trits")


if __name__ == "__main__":
    graph_replay()
    ternary_replay()
