"""Audit exact local-grade prefixes that leave the native prime invisible."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from random import Random

from affine_residual_carry_search import cap_four_audit
from congruence_dither_anchors import ball, dot, energy
from flint import fmpq_mat, fmpz


def lane_prefixes(width, grade):
    """Index one physical completion of every supported proper prefix."""
    return {word[:-1]: word for used, word in ball(width, grade) if used == grade}


def audit_affine_cell_mass():
    rng = Random(810)
    width, lanes, grade = 4, 2, 2
    source = [word for used, word in ball(width, grade) if used == grade]
    words = [left + right for left, right in product(source, repeat=lanes)]
    dimension = width * lanes
    cell_count = 0
    for codimension in range(1, 7):
        for _ in range(25):
            while True:
                normals = [
                    tuple(rng.randint(-1, 1) for _ in range(dimension))
                    for _ in range(codimension)
                ]
                reduced, rank = fmpq_mat(normals).rref()
                if rank == codimension:
                    break
            pivots = [
                next(j for j in range(dimension) if reduced[i, j]) for i in range(rank)
            ]
            pivot_counts = [
                sum(j // width == lane for j in pivots) for lane in range(lanes)
            ]
            bound = prod(
                sum(
                    Fraction(
                        comb(width - count, grade - s), (1 << s) * comb(width, grade)
                    )
                    for s in range(count + 1)
                    if 0 <= grade - s <= width - count
                )
                for count in pivot_counts
            )
            cells = Counter(tuple(dot(row, word) for row in normals) for word in words)
            assert Fraction(max(cells.values()), len(words)) <= bound
            assert bound <= (1 - Fraction(grade, 2 * width)) ** rank
            cell_count += len(cells)
    print("Uniform exact-grade mass bound audited on", cell_count, "affine cells")


def verify_section(prefix, completions, sites, weights, prime, cap):
    """Each maximal proper coalition has its own native affine lift."""
    dimension = len(weights)
    word = [0] * dimension
    for lane_sites, digits in zip(sites, completions):
        for i, value in zip(lane_sites, digits):
            word[i] = value
    assert energy(word) == cap
    assert all(
        tuple(word[i] for i in lane[:-1]) == values
        for lane, values in zip(sites, prefix)
    )
    mismatch = dot(word, weights) % prime
    assert mismatch
    for omitted in sites:
        pivot = omitted[-1]
        correction = 2 * (-mismatch * pow(2 * weights[pivot], -1, prime) % prime)
        native = word.copy()
        native[pivot] += correction
        assert dot(native, weights) % prime == 0
        assert all(
            tuple(native[i] for i in lane[:-1]) == values
            for lane, values in zip(sites, prefix)
        )
        assert all(
            sum(native[i] for i in lane) % 2 == sum(digits) % 2
            for lane, digits in zip(sites, completions)
        )
        assert all(native[i] == word[i] for i in range(dimension) if i != pivot)


def replay(n, prime, root, total_lanes, grades, use_norm, exhaust):
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    weights = tuple(pow(root, i, prime) for i in range(n))
    cap = sum(grades)
    width = n // total_lanes
    assert n == width * total_lanes
    sites = [
        tuple(lane + total_lanes * j for j in range(width))
        for lane in range(len(grades))
    ]
    if use_norm:
        assert cap ** (n // 2) < prime
    else:
        assert cap < 4
        audit = cap_four_audit(weights, prime)
        assert min(map(energy, audit)) > cap
    tables = [lane_prefixes(width, grade) for grade in grades]
    exact_count = prod(map(len, tables))
    if exhaust:
        queries = product(*(tuple(table) for table in tables))
    else:
        rng = Random(690)
        queries = (
            tuple(rng.choice(tuple(table)) for table in tables) for _ in range(128)
        )
    for tests, prefixes in enumerate(queries, 1):
        verify_section(
            prefixes,
            [table[reading] for table, reading in zip(tables, prefixes)],
            sites,
            weights,
            prime,
            cap,
        )
    if exhaust:
        assert tests == exact_count
    print(
        n,
        prime,
        "empty cap",
        cap,
        "depth",
        (width - 1) * len(grades),
        "local prefixes",
        tuple(map(len, tables)),
        "exact live branch count",
        exact_count,
        "audited",
        tests,
        flush=True,
    )


if __name__ == "__main__":
    audit_affine_cell_mass()
    replay(64, 67073, 1266, 8, [1, 1, 1], False, True)
    replay(
        32,
        79228162514264337593544297601,
        10036722331269305444635444603,
        8,
        [4] * 8,
        True,
        False,
    )
