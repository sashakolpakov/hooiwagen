"""Exact checks for monomial parameters with independent field scales."""

from itertools import combinations, product
from math import gcd

from projective_edge_votes import ONE, ball, price_flat, residue, times
from sympy import I, Poly, Symbol, gcdex

UNITS = (ONE, (-1, 0, 1), (0, 1, 1), (0, -1, 1))
T = Symbol("T")


def native_replay():
    # The donor-free profile menu consists of one singleton and three
    # remaining slots. The last coefficient runs over all Gaussian units.
    cap = 7
    assert 7**9 > 2**9 * cap**4
    words = set()
    per_parameter = []
    tested_fibers = 0
    pivot_tests = 0
    completions = 0
    for parameter in UNITS:
        # The exponent difference 9 exceeds the height threshold at B=7.
        # Nine and ten reduce to one and two modulo the unit group order.
        found = set()
        for singleton in range(4):
            first, second, third = [i for i in range(4) if i != singleton]
            for phase in UNITS:
                slots = [None] * 4
                slots[singleton] = singleton, ONE
                slots[first] = first, ONE
                slots[second] = first, parameter
                slots[third] = first, times(phase, times(parameter, parameter))
                hits, pivots, tuples = price_flat(slots, cap)
                tested_fibers += 1
                pivot_tests += pivots
                completions += tuples
                found.update(hits)
        words.update(found)
        per_parameter.append(len(found))

    reference = set()
    audited = 0
    for used, word in ball(cap):
        audited += 1
        if used and not residue(word):
            assert used == cap
            reference.add(word)
    assert audited == 12369
    assert len(reference) == 16
    assert words == reference
    assert (tested_fibers, pivot_tests, completions) == (64, 2688, 10240)
    assert per_parameter == [4, 8, 4, 0]
    print(
        f"Native: four exact parameters, {tested_fibers} rank-two Gaussian fibers, "
        f"{pivot_tests} pivot trials, {completions} completion tuples, "
        f"{per_parameter} words by parameter. All {len(words)} original minima "
        f"verified against {audited} physical words."
    )


def two_base_replay():
    # This constructed chart has 64 symbolic classes in the large group.
    # At the planted parameter all its physical digits have energy one.
    bases = (Poly(T, T, extension=I), Poly(T + 1 - I, T, extension=I))
    exponents = list(product(range(8), repeat=2))
    # At pair energy two we have H=(log 2)/2 < 7/20 and delta>3/20.
    # Thus the logarithmic packing bound is less than 33.
    bound = 33
    differences = {
        (b[0] - a[0], b[1] - a[1]) for a, b in combinations(exponents[: bound + 1], 2)
    }
    roots = set()
    equations = 0
    for first, second in sorted(differences):
        positive = bases[0] ** max(first, 0) * bases[1] ** max(second, 0)
        negative = bases[0] ** max(-first, 0) * bases[1] ** max(-second, 0)
        for phase in (1, -1, I, -I):
            polynomial = positive - negative.mul_ground(phase)
            assert not polynomial.is_zero
            equations += 1
            roots.update(polynomial.ground_roots())
    regular_roots = {
        root for root in roots if all(base.eval(root) != 0 for base in bases)
    }
    affordable = {
        root
        for root in regular_roots
        if all(abs(base.eval(root)) == 1 for base in bases)
    }
    assert I in affordable
    assert affordable == {I, -1}
    assert len(differences) == 61
    assert equations == 244
    assert len(regular_roots) == 13
    print(
        f"Synthetic two-base chart: {len(exponents)} symbolic classes, "
        f"{equations} exact root equations after deduplication, "
        f"{len(regular_roots)} regular candidates, affordable {sorted(map(str, affordable))}."
    )


def gaussian_power(unit, exponent):
    value = ONE
    for _ in range(exponent % 4):
        value = times(value, unit)
    return value


def independent_controls_replay():
    # Same exponent grid, but both controls are now completely free in Q(i).
    # Each branch fixes just one primitive monomial to a Gaussian unit.
    exponents = tuple(product(range(8), repeat=2))
    first_level = set()
    for left, right in combinations(exponents[:34], 2):
        a, b = (j - i for i, j in zip(left, right))
        divisor = gcd(a, b)
        first_level.add((a // divisor, b // divisor))
    after_one = set()
    for a, b in first_level:
        s, t, current_gcd = map(int, gcdex(a, b))
        assert current_gcd == a * s + b * t == 1
        # Rows (a,b),(-t,s) are a determinant-one change of variables.
        weighted = tuple((p * s + q * t, -b * p + a * q) for p, q in exponents)
        for unit in UNITS:
            fixed = tuple((gaussian_power(unit, i), j) for i, j in weighted)
            assert len({j for _, j in fixed}) > 6
            after_one.add(fixed)
    after_two = {
        tuple(times(coef, gaussian_power(unit, exponent)) for coef, exponent in fixed)
        for fixed in after_one
        for unit in UNITS
    }
    reference = {
        tuple(
            times(gaussian_power(first, i), gaussian_power(second, j))
            for i, j in exponents
        )
        for first, second in product(UNITS, repeat=2)
    }
    assert len(after_two) == 16
    assert after_two == reference
    print(
        f"Independent controls: {len(first_level)} primitive directions, "
        f"{len(after_one)} partially fixed charts, {len(after_two)} exact rank-one profiles."
    )


if __name__ == "__main__":
    native_replay()
    two_base_replay()
    independent_controls_replay()
