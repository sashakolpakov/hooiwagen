"""Exact state probabilities on A4 tensor Z[X]/(X^h+1), with coefficient norm.

A chart independently omits one of five coefficients in each of h blocks.
The remaining four coordinates form a basis of scalar readings modulo 3;
lift their residues to {-1,0,1} and fill the omitted coordinate over Z.
Run python3 experiments/root_lattice_basis_state.py.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import exp


def probabilities(h):
    sign = Fraction(1, 5 * h)
    return {-1: sign, 0: 1 - 2 * sign, 1: sign}


def fill(omit, signed):
    return signed[:omit] + (-sum(signed),) + signed[omit:]


def inverse_readings(x, omit):
    """The ternary measurements are the four retained coordinates modulo 3."""
    return tuple(a % 3 for j, a in enumerate(x) if j != omit)


def squared_norm(x):
    return sum(a * a for a in x)


def chart_masses(x, h):
    """Joint probabilities of a word and its five possible omitted coordinates."""
    digit = probabilities(h)
    out = []
    for omit in range(5):
        w = Fraction(int(sum(x) == 0), 5)
        for j, a in enumerate(x):
            if j != omit:
                w *= digit.get(a, 0)
        out.append(w)
    return out


def word_mass(blocks):
    h = len(blocks)
    mass = Fraction(1)
    for x in blocks:
        mass *= sum(chart_masses(x, h))
    return mass


def root_masses(h):
    p = Fraction(1, 5 * h)
    z = 1 - 2 * p
    one = (4 * h) * (2 * p) * z ** (4 * h - 1)
    two = 12 * h * p * p * z ** (4 * h - 2)
    each = Fraction(2, 5) * p * z ** (4 * h - 1) + Fraction(3, 5) * p * p * z ** (
        4 * h - 2
    )
    assert one + two == (20 * h) * each
    return each, one, two


def exhaustive_single_block():
    h = 1
    digit = probabilities(h)
    law = defaultdict(Fraction)
    branches = 0
    for omit in range(5):
        all_readings = set()
        for signed in product((-1, 0, 1), repeat=4):
            x = fill(omit, signed)
            readings = inverse_readings(x, omit)
            assert readings == tuple(v % 3 for v in signed)
            all_readings.add(readings)
            weight = Fraction(1, 5)
            for v in signed:
                weight *= digit[v]
            law[x] += weight
            branches += 1
        assert len(all_readings) == 3**4
    assert sum(law.values()) == 1
    for x, mass in law.items():
        charts = chart_masses(x, h)
        assert sum(charts) == mass
        # Conditioned on x, the omitted index can be unprepared using five
        # local weights; this removes its register without losing mass.
        assert sum(w / mass for w in charts) == 1
    roots = {x: mass for x, mass in law.items() if squared_norm(x) == 2}
    each, one, two = root_masses(1)
    assert len(roots) == 20 and set(roots.values()) == {each}
    assert sum(roots.values()) == one + two
    assert min(squared_norm(x) for x in law if any(x)) == 2
    print(
        f"h=1 exhaustive: {branches} chart/reading branches, {len(law)} physical words, "
        f"total mass 1, {len(roots)} roots of individual mass {each}, aggregate {one + two}"
    )


def main():
    exhaustive_single_block()
    for h in (1, 2, 4, 8, 16, 64, 256):
        each, one, two = root_masses(h)
        assert one > two and one + two < 1
        # All 20h oriented roots have the same law by block and coordinate
        # permutations. Verify the physical local weights for one of them.
        root = [(1, -1, 0, 0, 0)] + [(0, 0, 0, 0, 0)] * (h - 1)
        assert word_mass(root) == each
        print(
            f"h={h:3d} roots={20 * h:5d} one sampled nonzero={float(one):.9f} "
            f"two sampled nonzeros={float(two):.9f} root mass={float(one + two):.9f}"
        )
    # Write c=8/5, x=2/(5h). On [0,2/5], the derivative of
    # log(1-x)+c*x/(c-x) has the sign of x*(c*(2-c)-x), hence is
    # nonnegative. Therefore (4h-1)*log(1-x) >= -c.
    limit = (8 / 5) * exp(-8 / 5)
    print(
        f"sharp one-event uniform lower bound and limiting total root mass {limit:.9f}"
    )


if __name__ == "__main__":
    main()
