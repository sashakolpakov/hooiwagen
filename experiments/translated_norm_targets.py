"""Input-only replay of a translated pair of relative-norm selectors. Requires python-flint."""
import json
from functools import lru_cache

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_support_sphere import sphere
from relative_norm_affine_orbit import low_representative, parity_charts, search
from relative_norm_digits import (
    affine_words, bits, independent, magnitude_words, reduce_bits, relative_norm, solve_binary,
)
from relative_norm_unit_orbit import (
    circular_units, group_filtration, orbit_contains, signed_rotations, times, valuation,
)


def rotate_bits(word, step, length):
    step %= length
    return ((word << step) | (word >> (length - step))) & ((1 << length) - 1)


def oriented_intersections(first, second, n):
    """Each valid translate has one common parity for these two transverse charts."""
    base1, space1 = first
    base2, space2 = second
    left = tuple(space1.values())
    for t in range(n):
        right = tuple(rotate_bits(d, t, n) for d in space2.values())
        columns = left + right
        assert len(independent(columns)[0]) == len(columns)
        yield base1 ^ rotate_bits(base2, t, n), columns, left


def compile_high_fiber(anchor, physical_parity, chain, m):
    """Return the reduced high target and all response columns for adding 2*z."""
    v = valuation(anchor)
    assert v < m
    binary_word = tuple((physical_parity >> j) & 1 for j in range(2 * m))
    reference = relative_norm(binary_word)
    representative = low_representative(anchor, reference, v, chain)
    assert all((a - b) % 4 == 0 for a, b in zip(representative, reference, strict=True))
    directions = []
    for depth, unit in chain.items():
        if 2 * m - v <= depth < 3 * m - v:
            moved = times(representative, unit)
            assert all((a - b) % 4 == 0 for a, b in zip(representative, moved, strict=True))
            directions.append(bits([(b-a)//4 for a, b in zip(representative, moved, strict=True)]))
    space, _ = independent(directions)
    target = reduce_bits(bits([(a-b)//4 for a, b in zip(representative, reference, strict=True)]), space)

    even, odd = bits(binary_word[::2]), bits(binary_word[1::2])
    columns = []
    for j in range(2 * m):
        # [N(w+2*X^j)-N(w)]/4 mod 2 = even(w*X^j) + Y^j.
        half = rotate_bits(odd, j//2 + 1, m) if j % 2 else rotate_bits(even, j//2, m)
        columns.append(reduce_bits(half ^ (1 << (j % m)), space))
    return target, columns


def base_target(fbase, shift, fiber):
    target, columns = fiber
    for digit, moved, column in zip(fbase, shift, columns, strict=True):
        if ((digit + moved) // 2) % 2:
            target ^= column
    return target


def replay():
    n, p, omega = 16, 4166689, 3129791
    m = n // 2
    native = reduce_rows(native_basis(n, p, omega), .99)
    incumbent = min(map(energy, native))
    bound = incumbent - 1
    shifts = sorted({s for row in native for s in signed_rotations(row)}, key=lambda s: (energy(s), s))
    pair_best = min(energy([x-y for x, y in zip(a, b, strict=True)])
                    for i, a in enumerate(shifts) for b in shifts[:i])

    lower = reduce_rows(native_basis(m, p, omega**2 % p), .99)
    anchors = sorted({min(signed_rotations(row)) for row in lower}, key=lambda h: (energy(h), h))
    chain = dict(group_filtration(circular_units(m), m))
    orbit_classes = []
    for anchor in anchors:
        for same_orbit in orbit_classes:
            if orbit_contains(same_orbit[0], anchor, chain):
                same_orbit.append(anchor)
                break
        else:
            orbit_classes.append([anchor])
    assert len(anchors) == 4 and len(orbit_classes) == 3
    assert [71, 77] in [list(map(energy, same_orbit)) for same_orbit in orbit_classes]
    direct_tests = 0
    for anchor in anchors:
        control = search(anchor, p, omega, bound)
        assert control["status"] == "complete on the orbit"
        assert control["native_words_after_rotations"] == 0
        direct_tests += control["sign_tests"]

    # Choose the least-energy written lower anchor of each specified valuation.
    # A primitive odd-valuation direction and a unit direction are transverse modulo A.
    h1 = next(h for h in anchors if valuation(h) == 1)
    h2 = next(h for h in anchors if valuation(h) == 0)
    chart1, chart2 = next(parity_charts(h1)), next(parity_charts(h2))
    orientations = list(oriented_intersections(chart1, chart2, n))

    @lru_cache(maxsize=None)
    def high(anchor, physical_parity):
        return compile_high_fiber(anchor, physical_parity, chain, m)

    orientations_tried = parity_trials = magnitude_candidates = magnitude_trials = sign_trials = 0
    distinct_parities = set()
    # Search the exact next energy. Its parity determines the requisite shift parities.
    first_shifts = [(s, bits(s)) for s in shifts if energy(s) % 2 == bound % 2]
    second_shifts = [(s, bits(s)) for s in shifts if energy(s) % 2 != bound % 2]
    for s1, mask1 in first_shifts:
        for s2, mask2 in second_shifts:
            for t, (offset, columns, left) in enumerate(orientations):
                orientations_tried += 1
                solution = solve_binary(columns, offset ^ mask1 ^ mask2)
                if solution is None:
                    continue
                coefficients, kernel = solution
                assert not kernel
                parity = chart1[0] ^ mask1
                for j, direction in enumerate(left):
                    if coefficients >> j & 1:
                        parity ^= direction
                weight = parity.bit_count()
                if weight > bound or (bound - weight) % 4:
                    continue

                parity_trials += 1
                distinct_parities.add(parity)
                fiber1, fiber2 = high(h1, parity ^ mask1), high(h2, parity ^ mask2)
                physical_parity = [(parity >> j) & 1 for j in range(n)]
                odd_sites = [j for j, digit in enumerate(physical_parity) if digit]
                sign_columns = [fiber1[1][j] ^ (fiber2[1][j] << m) for j in odd_sites]
                for base in magnitude_words(physical_parity, bound):
                    magnitude_candidates += 1
                    if energy(base) != bound:
                        continue
                    magnitude_trials += 1
                    target = base_target(base, s1, fiber1) ^ (base_target(base, s2, fiber2) << m)
                    solved = solve_binary(sign_columns, target)
                    if solved is None:
                        continue
                    signs, free = solved
                    for assignment in affine_words(signs, free):
                        sign_trials += 1
                        f = base[:]
                        for j, site in enumerate(odd_sites):
                            if assignment >> j & 1:
                                f[site] = -f[site]
                        if evaluate(f, omega, p):
                            continue
                        moved = [tuple(x+y for x, y in zip(f, s, strict=True)) for s in (s1, s2)]
                        assert energy(f) == bound
                        assert all(orbit_contains(h, relative_norm(z), chain)
                                   for h, z in zip((h1, h2), moved, strict=True))
                        cheaper, nodes, stopped = sphere(native, energy(f)-1, None)
                        assert cheaper is None and not stopped
                        return {
                            "n": n, "p": p, "omega": omega, "lll_incumbent": incumbent,
                            "distinct_shifts": len(shifts), "least_nonzero_pair_difference": pair_best,
                            "lower_signed_rotation_classes": len(anchors),
                            "distinct_lower_circular_orbits": len(orbit_classes),
                            "lower_circular_orbit_anchor_energies":
                                [list(map(energy, same_orbit)) for same_orbit in orbit_classes],
                            "direct_sign_trials": direct_tests,
                            "first_anchor": h1, "second_anchor": h2, "shifts": [s1, s2],
                            "shift_energies": [energy(s1), energy(s2)], "relative_orientation": t,
                            "shifted_word_energies": list(map(energy, moved)), "winner": f,
                            "certified_minimum": energy(f), "orientations_tried": orientations_tried,
                            "affordable_parity_trials": parity_trials,
                            "distinct_affordable_parities": len(distinct_parities),
                            "magnitude_candidates": magnitude_candidates, "exact_energy_magnitude_trials": magnitude_trials,
                            "joint_sign_trials": sign_trials,
                            "winning_sign_nullity": len(free), "lower_sphere_nodes": nodes,
                        }
    raise AssertionError("The fixed translated fixture did not yield its expected strict improvement.")


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
