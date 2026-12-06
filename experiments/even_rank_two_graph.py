"""Enumerate an even negacyclic rank-two shell and test its line reflections.

Run python3 experiments/even_rank_two_graph.py. The shell search uses Python
integers. Exact arithmetic in Q[X]/(X^16+1) uses python-flint.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import lcm, prod
from time import perf_counter

from flint import fmpq_poly, fmpz, nmod_mat


SLOPE = (1, 0, 2, 1, 2, -1, 2, 2, 1, 0, 2, -1, 1, -1, 0, 2)
N = len(SLOPE)
MODULUS = fmpq_poly([1] + [0] * (N - 1) + [1])


def rotate(v):
    return (-v[-1],) + v[:-1]


def conjugate(v):
    return (v[0],) + tuple(-a for a in v[:0:-1])


def pack(x, y):
    return bytes(a + 4 for a in (*x, *y))


def rotate_packed(pair):
    return bytes([8 - pair[N - 1]]) + pair[:N - 1] + bytes([8 - pair[-1]]) + pair[N:-1]


def check_slope():
    a = SLOPE
    correlations = []
    for _ in range(N):
        correlations.append(sum(x * y for x, y in zip(SLOPE, a)))
        a = rotate(a)
    assert correlations[0] % 8 == 7 and all(v % 4 == 0 for v in correlations[1:])
    return correlations


def reference_graph():
    # The slope 1 + X^4 - X^8 + 2X^12 splits into four degree-four graphs.
    small_slope = (1, 1, -1, 2)
    shifts = [small_slope]
    for _ in range(3):
        shifts.append(rotate(shifts[-1]))
    correlations = [sum(a * b for a, b in zip(small_slope, shift)) for shift in shifts]
    assert correlations == [7, -4, 0, 4]
    roots = 0
    for x in product(range(-2, 3), repeat=4):
        energy = sum(v * v for v in x)
        if not 0 < energy <= 8:
            continue
        residues = [sum(v * shift[j] for v, shift in zip(x, shifts)) % 4 for j in range(4)]
        total = energy + sum((0, 1, 4, 1)[v] for v in residues)
        assert total >= 8
        if total == 8:
            roots += 1 << residues.count(2)
    assert roots == 240
    return roots


def period_deltas():
    # The two bitplanes encode all 16 residue coordinates at once.
    a, deltas = SLOPE, []
    for _ in range(N):
        entries = []
        for digit in (-1, 1, -2, 2):
            residues = [digit * c % 4 for c in a]
            low = sum((c & 1) << i for i, c in enumerate(residues))
            high = sum((c >> 1) << i for i, c in enumerate(residues))
            entries.append((digit, digit * digit, low, high))
        deltas.append(entries)
        a = rotate(a)
    return deltas


def nearest_words(low, high):
    word = []
    ties = []
    for i in range(N):
        residue = ((low >> i) & 1) + 2 * ((high >> i) & 1)
        word.append((0, 1, 2, -1)[residue])
        if residue == 2:
            ties.append(i)
    for choices in product((-2, 2), repeat=len(ties)):
        for i, value in zip(ties, choices):
            word[i] = value
        yield tuple(word)


def enumerate_shell():
    deltas = period_deltas()
    pair_set = set()
    tested = [0] * 9
    first_track = [0] * 9
    min_through_four = 17
    x = [0] * N

    def visit(start, energy, low, high):
        nonlocal min_through_four
        tested[energy] += 1
        if energy:
            twos = (high & ~low).bit_count()
            total = energy + low.bit_count() + 4 * twos
            if energy <= 4:
                min_through_four = min(min_through_four, total)
            if total < 16:
                raise AssertionError((tuple(x), total))
            if total == 16:
                first_track[energy] += 1 << twos
                for y in nearest_words(low, high):
                    pair_set.add(pack(x, y))
                    if energy < 8:
                        partner = tuple(-v for v in conjugate(tuple(x)))
                        pair_set.add(pack(conjugate(y), partner))
        if energy == 8:
            return
        for j in range(start, N):
            for digit, cost, lower, upper in deltas[j]:
                if energy + cost <= 8:
                    x[j] = digit
                    visit(j + 1, energy + cost, low ^ lower, high ^ upper ^ (low & lower))
            x[j] = 0

    visit(0, 0, 0, 0)
    zero = (0,) * N
    for j in range(N):
        for sign in (-4, 4):
            axis = zero[:j] + (sign,) + zero[j + 1:]
            pair_set.update((pack(axis, zero), pack(zero, axis)))
    assert sum(tested[1:5]) == 34_144 and min_through_four == 16
    assert len(pair_set) == 4 * N + 2 * sum(first_track[1:8]) + first_track[8] == 146_880
    return pair_set, tested, first_track


def orbit_representatives(shell):
    result = []
    for point in sorted(shell):
        if point not in shell:
            continue
        result.append(point)
        current = point
        for _ in range(2 * N):
            shell.remove(current)
            current = rotate_packed(current)
        assert current == point
    assert not shell and len(result) == 4590
    return result


@cache
def denominator_primes(d):
    factors = fmpz(d).factor()
    assert all(e == 1 for _, e in factors)
    return tuple(int(p) for p, _ in factors)


def neighbor_index(entries, denominator):
    # Columns of denominator * D_v on the free integral basis, transposed.
    polynomials = []
    for entry in entries:
        scaled = denominator * entry
        assert scaled.denom() == 1
        polynomials.append(tuple(int(scaled[j]) for j in range(N)))
    columns = []
    for first, second in (polynomials[:2], polynomials[2:]):
        for _ in range(N):
            columns.append(first + second)
            first, second = rotate(first), rotate(second)
    # All denominators in this fixture are squarefree, checked on factorization.
    return prod(p ** nmod_mat(columns, p).rank() for p in denominator_primes(denominator))


def line_data(pair):
    x, y = (tuple(c - 4 for c in part) for part in (pair[:N], pair[N:]))
    assert sum(z * z for z in (*x, *y)) == 16
    slope = fmpq_poly(list(SLOPE))
    px, py = fmpq_poly(list(x)), fmpq_poly(list(y))
    bx, by = fmpq_poly(list(conjugate(x))), fmpq_poly(list(conjugate(y)))
    second_coordinate = ((py - slope * px) % MODULUS) / 4
    assert int(second_coordinate.denom()) == 1
    hermitian_value = (px * bx + py * by) % MODULUS
    gcd, inverse, _ = hermitian_value.xgcd(MODULUS)
    assert gcd == 1 and (hermitian_value * inverse) % MODULUS == 1
    functionals = ((bx + slope * by) % MODULUS, 4 * by)
    entries = [(2 * coordinate * functional * inverse) % MODULUS
               for functional in functionals for coordinate in (px, second_coordinate)]
    denominator = lcm(*(int(entry.denom()) for entry in entries))
    slope_key = None
    if px:
        gcd, reciprocal, _ = px.xgcd(MODULUS)
        assert gcd == 1
        ratio = (py * reciprocal) % MODULUS
        slope_key = (int(ratio.denom()), tuple(int(v) for v in ratio.numer().coeffs()))
    return slope_key, denominator, neighbor_index(entries, denominator)


def main():
    start = perf_counter()
    roots = reference_graph()
    print(f"Reference graph has 4 × {roots} = {4 * roots} words at squared norm two.")
    print("Slope correlations", check_slope(), flush=True)
    shell, tested, first_track = enumerate_shell()
    print("Visited first-track words by squared norm 0..8", tested)
    print("Norm-16 pairs with fixed first-track energy 1..8", first_track[1:])
    print(f"Graph shell has {len(shell)} words at squared norm four "
          f"({perf_counter() - start:.2f} s).", flush=True)
    witness = pack((0,) * N, (4,) + (0,) * (N - 1))
    assert witness in shell and line_data(witness) == (None, 2, 2 ** N)
    reps = orbit_representatives(shell)
    denominators, orbit_counts, by_line = Counter(), Counter(), {}
    best_word = None
    for point in reps:
        key, den, index = line_data(point)
        assert by_line.setdefault(key, (den, index)) == (den, index)
        orbit_counts[key] += 1
        denominators[den] += 1
        candidate = (index, sum(digit != 4 for digit in point), point)
        if best_word is None or candidate < best_word:
            best_word = candidate
    multiplicities = sorted(Counter(orbit_counts.values()).items())
    assert multiplicities == [(1, 3892), (2, 228), (3, 42), (4, 12), (5, 4), (6, 8)]
    assert min(denominators) == 2 and max(denominators) == 18_817
    assert denominators[1] == 0 and denominators[2] == 78 and denominators[18_817] == 216
    print("Reflection denominator and number of signed rotation orbits",
          sorted(denominators.items()))
    print(f"The {len(by_line)} distinct K-lines contain the following orbit counts", multiplicities)
    indices = Counter(index for _, index in by_line.values())
    assert sorted(indices.items())[:3] == [(64, 2), (961, 24), (1024, 8)]
    print("Neighbor indices and counts of distinct K-lines", sorted(indices.items()))
    coordinates = [v - 4 for v in best_word[2]]
    print("An index-64 witness in unscaled coordinates", coordinates[:N], coordinates[N:])
    print(f"Integral reflections occur on {denominators[1]} of {len(reps)} orbits. "
          f"Elapsed time {perf_counter() - start:.2f} s.")


if __name__ == "__main__":
    main()
