"""Price all integral relative-carry targets from small transformed rows."""

from collections import Counter
from itertools import product
from math import isqrt, lcm

import numpy as np
from flint import fmpz_mat
from folded_anchor_windows import integer_rows
from relative_carry_collisions import physical_shell, relative_rows


def build_rows(n, prime, omega, scale, degree):
    eta = pow(omega, n // degree, prime)
    basis = [[0] * degree for _ in range(degree)]
    basis[0][0] = prime
    for j in range(1, degree):
        basis[j][0] = -pow(eta, j, prime)
        basis[j][j] = 1
    reduced = integer_rows(fmpz_mat(basis).lll())
    generator = min(reduced, key=lambda row: sum(z * z for z in row))
    assert sum(v * pow(eta, j, prime) for j, v in enumerate(generator)) % prime == 0
    orbit = []
    row = generator
    for _ in range(degree):
        orbit.append(row)
        row = [-row[-1], *row[:-1]]
    transformation = fmpz_mat(orbit)
    raw = fmpz_mat(relative_rows(scale, n, degree, prime, omega))
    numerator = transformation * raw
    assert transformation.det() and all(
        int(z) % prime == 0 for z in numerator.entries()
    )
    cleared = fmpz_mat(integer_rows(numerator / prime))
    assert transformation * raw == prime * cleared
    print(
        "n, p, d, scale, generator energy, raw height, cleared height, determinant bits",
        n,
        prime,
        degree,
        scale,
        sum(z * z for z in generator),
        max(abs(int(z)) for z in raw.entries()),
        max(abs(int(z)) for z in cleared.entries()),
        abs(int(transformation.det())).bit_length(),
    )
    return transformation, raw, cleared


def sparse_histogram(cleared, cap):
    d = cleared.nrows()
    n = cleared.ncols()
    states = Counter({(0, (0,) * d): 1})
    transitions = 0
    largest = 1
    for j in range(n):
        column = [int(cleared[i, j]) for i in range(d)]
        new = Counter()
        for (energy, score), count in states.items():
            radius = isqrt(cap - energy)
            for digit in range(-radius, radius + 1):
                key = tuple(v + digit * w for v, w in zip(score, column))
                new[energy + digit * digit, key] += count
                transitions += 1
        states = new
        largest = max(largest, len(states))
    del states[0, (0,) * d]
    return states, transitions, largest


def select_by_integrality(transformation, counts):
    inv = transformation.inv()
    den = lcm(*(int(z.denominator) for z in inv.entries()))
    numerator = integer_rows(inv * den)
    output = Counter()
    for (energy, key), count in counts.items():
        lifted = tuple(sum(a * b for a, b in zip(row, key)) for row in numerator)
        if all(v % den == 0 for v in lifted):
            output[energy, tuple(v // den for v in lifted)] += count
    return output


def direct_count(n, prime, omega, raw, cap):
    rows = integer_rows(raw)
    true = Counter()
    for energy in range(1, cap + 1):
        for x in physical_shell(n, energy):
            if sum(v * pow(omega, i, prime) for i, v in enumerate(x)) % prime:
                continue
            vals = [sum(a * b for a, b in zip(x, row)) for row in rows]
            assert all(z % prime == 0 for z in vals)
            true[energy, tuple(z // prime for z in vals)] += 1
    return true


def sparse_test(n, p, w, scale, d, cap):
    transformation, raw, cleared = build_rows(n, p, w, scale, d)
    if n == 8:
        assert tuple(integer_rows(transformation)[0]) == (-3, 4, 0, 0)
    counts, transitions, largest = sparse_histogram(cleared, cap)
    found = select_by_integrality(transformation, counts)
    oracle = direct_count(n, p, w, raw, cap)
    assert found == oracle
    zero = (0,) * d
    unit = (1, *([0] * (d - 1)))
    shapes = Counter()
    for (energy, _), ways in found.items():
        shapes[energy] += ways
    print(
        "graded key bins before, graded keys after, physical mass before, after, transitions, peak states",
        len(counts),
        len(found),
        sum(counts.values()),
        sum(found.values()),
        transitions,
        largest,
    )
    print(
        "native shell counts",
        sorted(shapes.items()),
        "zero/unit through cap",
        [(e, found[e, zero], found[e, unit]) for e in sorted(shapes)],
    )
    if n == 8:
        print("genuine target bins", sorted(found.items()))
        assert found[6, zero] == 0 and found[6, unit] == 2


def shell_sizes(n, cap):
    counts = [1] + [0] * cap
    for _ in range(n):
        new = []
        for e in range(cap + 1):
            new.append(
                counts[e] + 2 * sum(counts[e - a * a] for a in range(1, isqrt(e) + 1))
            )
        counts = new
    return counts


def two_counter_test(n, p, w, scale, cap):
    transformation, raw, cleared = build_rows(n, p, w, scale, 2)
    # The number in any state at any step is bounded by the full physical ball.
    sizes = shell_sizes(n, cap)
    assert sum(sizes) <= np.iinfo(np.uint32).max
    coordinates = integer_rows(cleared)
    h0, h1 = [max(abs(v) for v in row) for row in coordinates]
    tables = [
        np.zeros((1 + 2 * e * h0, 1 + 2 * e * h1), dtype=np.uint32)
        for e in range(cap + 1)
    ]
    tables[0][0, 0] = 1
    updates = 0
    for x, y in zip(*coordinates):
        for e in reversed(range(1, cap + 1)):
            for a in range(1, isqrt(e) + 1):
                src = tables[e - a * a]
                for digit in (a, -a):
                    i = a * a * h0 + digit * x
                    j = a * a * h1 + digit * y
                    tables[e][i : i + src.shape[0], j : j + src.shape[1]] += src
                    updates += src.size
    for e, t in enumerate(tables):
        assert int(t.sum()) == sizes[e]
    orbit = integer_rows(transformation)
    output = Counter()
    tested = 0
    for e in range(1, cap + 1):
        # All true integer carries obey this bound, so the scan is exhaustive.
        radius = e * (p - 1) // (2 * p)
        for y in product(range(-radius, radius + 1), repeat=2):
            tested += 1
            i, j = [sum(a * b for a, b in zip(row, y)) for row in orbit]
            if abs(i) <= e * h0 and abs(j) <= e * h1:
                count = int(tables[e][e * h0 + i, e * h1 + j])
                if count:
                    output[e, y] = count
    # Independent original-modulus cyclic transfer. Only used to check shell counts.
    audit = [np.zeros(p, dtype=np.uint32) for _ in range(cap + 1)]
    audit[0][0] = 1
    for i in range(n):
        a = pow(w, i, p)
        for e in reversed(range(1, cap + 1)):
            for d in range(1, isqrt(e) + 1):
                audit[e] += np.roll(audit[e - d * d], d * a) + np.roll(
                    audit[e - d * d], -d * a
                )
    totals = [
        sum(c for (f, _), c in output.items() if f == e) for e in range(1, cap + 1)
    ]
    assert totals == [int(audit[e][0]) for e in range(1, cap + 1)]
    print(
        "two-counter dense entries, additions, occupied graded keys, trial signatures, genuine bins",
        sum(t.size for t in tables),
        updates,
        sum(np.count_nonzero(t) for t in tables[1:]),
        tested,
        len(output),
    )
    print(
        "two-counter exact shell counts", totals, "genuine bins", sorted(output.items())
    )
    # Recover every physical rank while discarding successive column factors.
    # In ascending energy the subtraction reads the already recovered prefix table.
    states = {}
    for (energy, signature), count in output.items():
        i, j = [sum(a * b for a, b in zip(row, signature)) for row in orbit]
        for rank in range(count):
            states[energy, signature, rank] = (energy, i, j, rank, [])
    subtractions = 0
    prefix_lookups = 0
    for x, y in reversed(list(zip(*coordinates))):
        for e in range(1, cap + 1):
            for a in range(1, isqrt(e) + 1):
                src = tables[e - a * a]
                for digit in (a, -a):
                    i = a * a * h0 + digit * x
                    j = a * a * h1 + digit * y
                    dest = tables[e][i : i + src.shape[0], j : j + src.shape[1]]
                    assert np.all(dest >= src)
                    dest -= src
                    subtractions += src.size
        for key, (e, i, j, rank, word) in states.items():
            radius = isqrt(e)
            for digit in range(-radius, radius + 1):
                f = e - digit * digit
                g, h = i - digit * x, j - digit * y
                if abs(g) > f * h0 or abs(h) > f * h1:
                    continue
                ways = int(tables[f][f * h0 + g, f * h1 + h])
                prefix_lookups += 1
                if rank < ways:
                    word.append(digit)
                    states[key] = (f, g, h, rank, word)
                    break
                rank -= ways
            else:
                raise AssertionError("rank outside physical fiber")
    assert subtractions == updates
    assert all(not t.any() for t in tables[1:])
    raw_rows = integer_rows(raw)
    words = set()
    for (energy, signature, _), (e, i, j, rank, revword) in states.items():
        assert (e, i, j, rank) == (0, 0, 0, 0)
        word = tuple(reversed(revword))
        assert sum(a * a for a in word) == energy
        assert sum(a * pow(w, l, p) for l, a in enumerate(word)) % p == 0
        assert [sum(a * b for a, b in zip(row, word)) for row in raw_rows] == [
            p * s for s in signature
        ]
        words.add(word)
    assert len(words) == sum(totals)
    print(
        "two-counter unranked physical words, subtractions, prefix lookups",
        len(words),
        subtractions,
        prefix_lookups,
    )


def main():
    for s in (7, 9):
        sparse_test(8, 337, 191, s, 4, 6)
    sparse_test(16, 1153, 194, 1, 8, 4)
    build_rows(64, 67073, 1266, 1, 32)
    build_rows(128, 6394600193, 2277866849, 1, 64)
    two_counter_test(64, 67073, 1266, 1, 4)


if __name__ == "__main__":
    main()
