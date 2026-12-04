"""Check the explicit index-two native direction for the single binary guard.

For each degree use a split prime, an exact native row X^5-c, and physical
integer multiplication in the signed power basis. Compare the resulting
binary kernel with the orbit calculation on i=1+4s mod n. The quotient test
also keeps the middle coefficient lost by the adjoint guard.

Run with standard Python. These finite checks are independent of the
valuation-growth proof for arbitrary dyadic degree.
"""

import argparse
import json
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor


def monomial(n, exponent, coefficient=1):
    quotient, site = divmod(exponent, n)
    return {site: -coefficient if quotient % 2 else coefficient}


def add(left, right):
    result = left.copy()
    for site, value in right.items():
        result[site] = result.get(site, 0) + value
    return {site: value for site, value in result.items() if value}


def multiply(n, left, right):
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            result = add(result, monomial(n, i + j, a * b))
    return result


def conjugate(n, word):
    result = {}
    for site, value in word.items():
        result = add(result, monomial(n, -site, value))
    return result


def physical_reading(n, word):
    conjugated = conjugate(n, word)
    mask = 0
    for h in range(n // 4):
        sign, site = divmod(pow(5, h, 2 * n), n)
        value = word.get(site, 0) - conjugated.get(site, 0)
        mask |= ((-value if sign else value) % 2) << h
    return mask


def native_value(word, omega, prime):
    return sum(value * pow(omega, site, prime) for site, value in word.items()) % prime


def binary_relations(columns):
    """Track original column labels through elimination to give the kernel."""
    pivots = {}
    relations = []
    for j, value in enumerate(columns):
        coords = 1 << j
        while value:
            lead = value.bit_length() - 1
            if lead not in pivots:
                pivots[lead] = (value, coords)
                break
            old, labels = pivots[lead]
            value ^= old
            coords ^= labels
        if not value:
            relations.append(coords)
    return len(pivots), relations


def linear_sum(columns, coefficients):
    return reduce(xor, (x for j, x in enumerate(columns) if coefficients & (1 << j)), 0)


def adjoint_guard(mask, d):
    return mask ^ sum(((mask >> j) & 1) << (-j % d) for j in range(d))


def real_quotient(mask, d):
    """Multiply by 1/G=I mod 2, then project modulo the integral real subring."""
    e = d // 2
    shifted = (mask >> e) | ((mask % (1 << e)) << e)
    paired = sum(
        (((shifted >> j) ^ (shifted >> (d - j))) & 1) << (j - 1) for j in range(1, e)
    )
    return paired | (((shifted >> e) & 1) << (e - 1))


def permutation_orbits(permutation):
    unseen = set(range(len(permutation)))
    output = []
    while unseen:
        site = min(unseen)
        orbit = {site}
        site = permutation[site]
        while site not in orbit:
            orbit.add(site)
            site = permutation[site]
        unseen.difference_update(orbit)
        output.append(orbit)
    return output


def test_degree(n):
    # 12289-1 is divisible by 4096, hence the same prime works at every degree tested.
    prime = 12289
    omega = next(a for a in range(2, prime) if pow(a, n, prime) == prime - 1)
    c = pow(omega, 5, prime)
    v = add(monomial(n, 5), monomial(n, 0, -c))
    assert native_value(v, omega, prime) == 0
    # (X^5-X^-5)/(X-X^-1) is a unit at X=1 modulo 2.
    xi = {}
    for power in (-4, -2, 0, 2, 4):
        xi = add(xi, monomial(n, power))
    delta = add(monomial(n, 1), monomial(n, -1, -1))
    skew = add(v, {j: -x for j, x in conjugate(n, v).items()})
    assert multiply(n, delta, xi) == skew and sum(xi.values()) % 2 == 1

    d, e = n // 4, n // 8
    physical_sites = [pow(5, h, n) for h in range(d)]
    index = {value: h for h, value in enumerate(physical_sites)}
    columns = []
    for j in range(e):
        alpha = (
            monomial(n, 0) if j == 0 else add(monomial(n, 4 * j), monomial(n, -4 * j))
        )
        row = multiply(n, alpha, v)
        assert native_value(row, omega, prime) == 0
        col = physical_reading(n, row)
        predicted = 1 << index[5 % n]
        if j:
            predicted = (1 << index[(5 + 4 * j) % n]) ^ (1 << index[(5 - 4 * j) % n])
        assert col == predicted
        columns.append(col)
    assert binary_relations(columns)[0] == e
    guard = [adjoint_guard(word, d) for word in columns]
    rank, kernel = binary_relations(guard)
    assert rank == e - 1 and len(kernel) == 1

    # i -> 10-i^-1 acts as F(s)=2+s/(1+4s) at i=1+4s.
    permutation = []
    for s in range(d):
        mapped = (10 - pow(1 + 4 * s, -1, n)) % n
        target = (mapped - 1) // 4
        assert target == (2 + s * pow(1 + 4 * s, -1, d)) % d
        permutation.append(target)
    orbits = permutation_orbits(permutation)
    assert orbits == [set(range(0, d, 2)), set(range(1, d, 2))]
    # Both the reflection and reciprocal preserve parity of s. The missing
    # fixed site i=5+n/2 lies in the odd orbit at every n>=16.
    assert all(((pow(1 + 4 * s, -1, n) - 1) // 4) % 2 == s % 2 for s in range(d))
    assert ((5 + n // 2 - 1) // 4) % 2
    expected = sum(
        1 << h for h, i in enumerate(physical_sites) if ((i - 1) // 4) % 2 == 0
    )
    assert linear_sum(columns, kernel[0]) == expected
    assert real_quotient(expected, d) == 1 << (e - 1)
    quotient_rank, quotient_kernel = binary_relations(
        [real_quotient(col, d) for col in columns]
    )
    assert quotient_rank == e and not quotient_kernel
    exhaustive = 0
    if n <= 64:
        # Count every candidate increment separately from the tracked kernel witness.
        exhaustive = 1 << e
        accepted = [
            z for z in range(exhaustive) if not adjoint_guard(linear_sum(columns, z), d)
        ]
        assert accepted == [0, kernel[0]]
    return {
        "degree": n,
        "prime": prime,
        "root": omega,
        "native_constant": c,
        "subfield_rank": e,
        "guard_nullity": e - rank,
        "permutation_orbit_sizes": [len(orbit) for orbit in orbits],
        "real_quotient_rank": quotient_rank,
        "exact_partition_order": 1,
        "exhaustively_checked_binary_parameters": exhaustive,
    }


def signed_half_words(n):
    """Distinct words of coefficient l1 norm at most two."""
    yield {}
    for i in range(n):
        for value in (-2, -1, 1, 2):
            yield {i: value}
    for i, j in combinations(range(n), 2):
        for a, b in product((-1, 1), repeat=2):
            yield {i: a, j: b}


def blind_native_shell(n, prime, omega, budget):
    assert budget <= 4 and pow(omega, n, prime) == prime - 1
    buckets = defaultdict(list)
    for word in signed_half_words(n):
        buckets[native_value(word, omega, prime)].append(word)

    # Every integral word of squared norm at most four has l1 norm at most four.
    # Any such word splits into two of the enumerated halves.
    shell = defaultdict(set)
    pair_checks = 0
    for residue, words in buckets.items():
        for left in words:
            for right in buckets.get(-residue % prime, ()):
                pair_checks += 1
                word = add(left, right)
                energy = sum(x * x for x in word.values())
                if 0 < energy <= budget:
                    shell[energy].add(tuple(sorted(word.items())))
    minimum = min(shell)
    return shell[minimum], {
        "half_words": sum(map(len, buckets.values())),
        "occupied_residues": len(buckets),
        "ordered_pair_checks": pair_checks,
        "shell_counts": [len(shell[energy]) for energy in range(1, budget + 1)],
        "minimum": minimum,
    }


def angular_key(n, packing, tag, word):
    """Exact quotient coordinates of (tag-I)y, including the middle."""
    d, e = n // 4, n // 8
    packed = multiply(n, packing, word)
    skew = add(packed, {j: -a for j, a in conjugate(n, packed).items()})
    y = []
    for h in range(d):
        sign, site = divmod(pow(5, h, 2 * n), n)
        y.append((-1 if sign else 1) * skew.get(site, 0))
    output = [tag * y[h] + (y[h + e] if h < e else -y[h - e]) for h in range(d)]
    middle = output[e]
    assert middle == tag * y[e] - y[0]
    return [output[h] + output[d - h] for h in range(1, e)] + [middle]


def cheap_keys(columns, sites, cap, modulus):
    """Direct signed-unit enumeration is exhaustive at these local caps (<4)."""
    assert 0 <= cap < 4
    size = len(columns[0])
    keys = {(0,) * size}
    considered = 1
    for count in range(1, cap + 1):
        for support in combinations(sites, count):
            for signs in product((-1, 1), repeat=count):
                key = tuple(
                    sum(sign * columns[i][j] for sign, i in zip(signs, support))
                    % modulus
                    for j in range(size)
                )
                keys.add(key)
                considered += 1
    return keys, considered


def joint_rows(n, angular_columns, rows, budget, modulus, rotations, rotation_keys):
    # Quotient rows are numbered 1,...,n/8; n/8 denotes the middle one.
    columns = [tuple(col[j - 1] for j in rows) for col in angular_columns]
    sites = [i for i, col in enumerate(columns) if any(col)]
    cap = budget * len(sites) // n
    keys, considered = cheap_keys(columns, sites, cap, modulus)
    energies = []
    matches = 0
    for word, actual in zip(rotations, rotation_keys):
        energy = sum(word.get(i, 0) ** 2 for i in sites)
        key = tuple(actual[j - 1] % modulus for j in rows)
        if energy <= cap:
            assert key in keys
        matches += key in keys
        energies.append(energy)
    assert sum(energies) == budget * len(sites) and min(energies) <= cap
    return {
        "rows": rows,
        "support_size": len(sites),
        "local_cap": cap,
        "candidate_subwords": considered,
        "distinct_modular_keys": len(keys),
        "low_energy_rotations": sum(energy <= cap for energy in energies),
        "rotations_with_listed_key": matches,
    }


def nested_rows(n, columns, budget, modulus, rotations, rotation_keys):
    periods = (8, 16, 32)
    sites = {q: {i for i in range(n) if i % q < 6} for q in periods}
    caps = {q: 6 * budget // q for q in periods}
    assert sites[32] < sites[16] < sites[8] and (caps[32], caps[16]) == (0, 1)
    rows = (n // 8, n // 16)  # Middle row and d/4 in one chart.
    row_columns = [tuple(col[j - 1] for j in rows) for col in columns]
    assert all(not any(col) for i, col in enumerate(row_columns) if i not in sites[16])
    keys, considered = cheap_keys(
        row_columns, sorted(sites[16] - sites[32]), 1, modulus
    )
    assert considered == 25 and all(key[0] == 0 for key in keys)
    survivors = set(range(n))
    separate_counts = {}
    cumulative_counts = {}
    for q in periods:
        passing = {
            j
            for j, word in enumerate(rotations)
            if sum(a * a for i, a in word.items() if i in sites[q]) <= caps[q]
        }
        separate_counts[q] = len(passing)
        survivors.intersection_update(passing)
        cumulative_counts[q] = len(survivors)
    assert survivors
    surviving_keys = {
        tuple(rotation_keys[j][h - 1] % modulus for h in rows) for j in survivors
    }
    assert surviving_keys <= keys
    return {
        "period_caps": caps,
        "rotations_per_separate_budget": separate_counts,
        "rotations_passing_all_budgets_so_far": cumulative_counts,
        "rows": rows,
        "candidate_subwords": considered,
        "candidate_keys": sorted(keys),
        "surviving_orbit_keys": sorted(surviving_keys),
    }


def sparse_key_replay():
    n, prime, omega, budget = 64, 67073, 1266, 4
    minima, search = blind_native_shell(n, prime, omega, budget)
    minimum = search["minimum"]
    # This representative comes from the completed join; it supplies no search key.
    anchor = dict(min(minima))
    rotations = [multiply(n, monomial(n, j), anchor) for j in range(n)]
    orbit = {
        tuple(sorted((i, sign * a) for i, a in word.items()))
        for word in rotations
        for sign in (-1, 1)
    }
    assert orbit == minima and minimum == budget
    t = 1 << (4 * isqrt(budget)).bit_length()
    bound = 2 * isqrt(budget) * sum(t**j for j in range(4))
    tag = 1 << (4 * bound).bit_length()
    modulus = 1 << (4 * (tag + 1) * bound).bit_length()
    packing = {}
    for j in range(4):
        packing = add(packing, monomial(n, -1 - j, (-t) ** j))
    columns = [angular_key(n, packing, tag, {i: 1}) for i in range(n)]
    middle_support = {i for i, col in enumerate(columns) if col[-1]}
    assert middle_support == set(range(6)) | set(range(n // 2, n // 2 + 6))
    starts = list(range(0, n // 2 - 5, 6))
    blocks = [{(i + start) % n for i in middle_support} for start in starts]
    assert len(set.union(*blocks)) == len(middle_support) * len(blocks)
    rotation_keys = [angular_key(n, packing, tag, word) for word in rotations]
    vacant_counts = []
    for j, word in enumerate(rotations):
        vacancies = [s for s, block in zip(starts, blocks) if block.isdisjoint(word)]
        for s in vacancies:
            # A wrap changes all signs together and preserves a zero reading.
            assert rotation_keys[(j - s) % n][-1] == 0
        vacant_counts.append(len(vacancies))
    numerator = len(blocks) * (n - minimum * len(middle_support))
    guaranteed = -(-numerator // n)
    assert sum(vacant_counts) >= numerator and max(vacant_counts) >= guaranteed
    e = n // 8
    row_sets = [(e,), (e, 1), (e, 1, 2), (1,), (1, 2), (1, 2, 3)]
    return {
        "degree": n,
        "prime": prime,
        "root": omega,
        "search": search,
        "anchor": sorted(anchor.items()),
        "signed_orbit_size": len(orbit),
        "packing_base": t,
        "tag": tag,
        "key_modulus": modulus,
        "middle_support": sorted(middle_support),
        "block_starts": starts,
        "guaranteed_vacant_blocks": guaranteed,
        "vacant_block_histogram_over_n_rotations": dict(
            sorted(Counter(vacant_counts).items())
        ),
        "nested_keys": nested_rows(
            n, columns, budget, modulus, rotations, rotation_keys
        ),
        "joint_keys": [
            joint_rows(n, columns, rows, minimum, modulus, rotations, rotation_keys)
            for rows in row_sets
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sparse-key", action="store_true", help="run the degree-64 sparse-key replay"
    )
    args = parser.parse_args()
    result = (
        sparse_key_replay()
        if args.sparse_key
        else [test_degree(2**j) for j in range(4, 11)]
    )
    print(json.dumps(result, indent=2))
