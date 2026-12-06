"""Exact amplitudes for coherent uniformization of a scalar closure of a box.

The accepted branch uses P_0 followed by the explicitly computable overlap
correction 1/c(x), deletion of zero, and a canonical-orbit character phase.
Only its accepted amplitudes are simulated: a complete circuit with synthesized
rotation angles is not generated. Inputs include nonorthogonal integral scalar
actions with very large coefficients. This is not a shortest-state factory.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
import json

from coherent_sectors import ROOTS, mul


def identity(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def matmul(a, b):
    d = len(a)
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(d))
                       for j in range(d)) for i in range(d))


def transpose(a):
    return tuple(zip(*a))


def apply(a, x):
    return tuple(sum(z * y for z, y in zip(row, x)) for row in a)


def energy(g, x):
    return sum(z * y for z, y in zip(x, apply(g, x)))


def instance(d, shear):
    p, pinv = identity(d), identity(d)
    for i, j, a in ((0, d - 1, shear), (1, 0, 1)):
        s, sinv = [list(row) for row in identity(d)], [list(row) for row in identity(d)]
        s[i][j], sinv[i][j] = a, -a
        p, pinv = matmul(s, p), matmul(pinv, sinv)
    assert matmul(p, pinv) == identity(d)
    j0 = tuple(tuple((-1 if i % 2 == 0 else 1)
                     if j == (i + 1 if i % 2 == 0 else i - 1) else 0
                     for j in range(d)) for i in range(d))
    g0 = identity(d) if d == 2 else (
        (2, 0, 1, 1), (0, 2, -1, 1), (1, -1, 2, 0), (1, 1, 0, 2))
    j = matmul(pinv, matmul(j0, p))
    g = matmul(transpose(p), matmul(g0, p))
    assert matmul(j, j) == tuple(tuple(-x for x in row) for row in identity(d))
    assert matmul(transpose(j), matmul(g, j)) == g
    return g, j


def check_case(d, shear, bound):
    g, j = instance(d, shear)
    m = 4
    zero = (0,) * d
    box = tuple(product(range(-bound, bound + 1), repeat=d))
    size = len(box)
    sqrt_size = isqrt(size)
    assert sqrt_size ** 2 == size
    counts = Counter()
    for x in box:
        y = x
        for _ in range(m):
            counts[y] += 1
            assert energy(g, y) == energy(g, x)
            y = apply(j, y)
        assert y == x
    support = tuple(sorted(counts))
    assert size <= len(support) <= m * size
    assert all(1 <= c <= m for c in counts.values())

    raw = {x: Fraction(c, m * sqrt_size) for x, c in counts.items()}
    accepted = {x: amp / counts[x] for x, amp in raw.items() if x != zero}
    assert set(accepted.values()) == {Fraction(1, m * sqrt_size)}
    success = sum(amp ** 2 for amp in accepted.values())
    assert success == Fraction(len(support) - 1, m * m * size)
    assert success >= Fraction(size - 1, m * m * size)

    # Canonicalization and orbit-exponent recovery are explicit finite searches.
    canonical, exponent = {}, {}
    for x in accepted:
        orbit = [x]
        for _ in range(m - 1):
            orbit.append(apply(j, orbit[-1]))
        assert len(set(orbit)) == m
        c = min(orbit)
        y = c
        for h in range(m):
            if y == x:
                canonical[x], exponent[x] = c, h
                break
            y = apply(j, y)
        assert x in canonical

    baseline_energy = defaultdict(Fraction)
    for x, amp in accepted.items():
        baseline_energy[energy(g, x)] += amp ** 2
    for a in range(m):
        state = {x: mul((amp, Fraction(0)), ROOTS[(-a * exponent[x]) % m])
                 for x, amp in accepted.items()}
        transformed = {apply(j, x): value for x, value in state.items()}
        assert transformed == {x: mul(ROOTS[a], value) for x, value in state.items()}
        by_energy = defaultdict(Fraction)
        for x, value in state.items():
            by_energy[energy(g, x)] += value[0] ** 2 + value[1] ** 2
        assert by_energy == baseline_energy

    # Check the same distribution through a scalar-sector measurement of a
    # diagonal mixture. Each nonzero basis vector contributes exactly 1/m.
    for a in range(m):
        sector_energy = defaultdict(Fraction)
        for x in accepted:
            sector_energy[energy(g, x)] += Fraction(1, m * len(accepted))
        assert sum(sector_energy.values()) == Fraction(1, m)
        assert {e: p * m for e, p in sector_energy.items()} == {
            e: p / success for e, p in baseline_energy.items()}

    return {
        "dimension": d, "ring_degree": 2, "ring_rank": d // 2,
        "shear": shear, "box_bound": bound, "box_size": size,
        "scalar_group_size": m, "support_size": len(support),
        "nonzero_orbit_count": len(set(canonical.values())),
        "overlap_histogram": dict(sorted(Counter(counts.values()).items())),
        "success_probability_after_zero_removal": str(success),
        "proved_lower_bound_evaluated": str(Fraction(size - 1, m * m * size)),
        "max_scalar_entry_bits": max(abs(z).bit_length() for row in j for z in row),
        "max_support_coordinate_bits": max(abs(z).bit_length() for x in support for z in x),
        "uniform_accepted_amplitudes": True,
        "all_four_character_eigenstate_checks": True,
        "all_character_energy_distributions_equal": True,
        "diagonal_mixture_sector_conditioning_preserves_energy": True,
    }


def main():
    cases = [check_case(d, shear, bound) for d, shear, bound in (
        (2, 0, 1), (2, 1, 1), (2, 17, 2), (2, 2 ** 20, 1),
        (4, 1, 1), (4, 17, 1), (4, 2 ** 20, 1))]
    flat_reference = []
    for k in range(7):
        n = 2 ** k
        positions, shortest, m = 3 ** n - 1, 2 * n, 2 * n
        assert positions % m == 0
        flat_reference.append({
            "degree": n, "nonzero_positions": str(positions),
            "positions_per_sector": str(positions // m),
            "shortest_multiplicity_per_sector": 1,
            "shortest_probability_before": str(Fraction(shortest, positions)),
            "shortest_probability_after_conditioning": str(Fraction(1, positions // m))})
    result = {"cases": cases, "flat_euclidean_family": flat_reference,
              "all_checks_passed": True,
              "full_rotation_circuits_synthesized": False,
              "shortest_vector_state_factory_implemented": False,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"cases": len(cases), "euclidean_degrees": 7,
                      "all_checks_passed": True, "results": str(target)}))


if __name__ == "__main__":
    main()
