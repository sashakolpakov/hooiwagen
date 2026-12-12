"""Recover native two-planes from independently priced quadratic spans."""

from collections import Counter, defaultdict
from math import comb, isqrt, lcm

from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpq, fmpq_mat, fmpz_mat


class RowBasis:
    def __init__(self):
        self.rows = {}
        self.words = []

    def add(self, values, word=None):
        row = list(map(fmpq, values))
        for pivot, old in sorted(self.rows.items()):
            coefficient = row[pivot]
            if coefficient:
                row[pivot:] = [a - coefficient * b for a, b in zip(row[pivot:], old[pivot:])]
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is not None:
            self.rows[pivot] = [value / row[pivot] for value in row]
            self.words.append(word)


def monomials(word):
    return (1, *word, *(a * b for i, a in enumerate(word) for b in word[i:]))


def transfer(weights, cap, modulus, work):
    basis = RowBasis()
    basis.add([1], ())
    live = {(0, 0): basis}
    counts = {(0, 0): 1}
    for i, weight in enumerate(weights):
        next_live = defaultdict(RowBasis)
        next_counts = Counter()
        for (grade, label), basis in live.items():
            limit = isqrt(cap - grade)
            for digit in (1,) if i == 0 else range(-limit, limit + 1):
                state = grade + digit * digit, (label + digit * weight) % modulus
                next_counts[state] += counts[grade, label]
                for prefix in basis.words:
                    word = prefix + (digit,)
                    next_live[state].add(monomials(word), word)
                    work["quadratic_rows"] += 1
        live, counts = next_live, next_counts
    return live, counts


def rotate(word):
    return (-word[-1], *word[:-1])


def anti_rows(words, n):
    basis = RowBasis()
    m = n // 2
    for word in words:
        for _ in range(m):
            turned = tuple(-value for value in word[m:]) + word[:m]
            basis.add(a * b - c * d for a, c in zip(word, turned) for b, d in zip(word, turned))
            word = rotate(word)
    return list(basis.rows.values())


def kernel_rows(matrix):
    reduced, rank = matrix.rref()
    width = matrix.ncols()
    pivots = [next(j for j in range(width) if reduced[i, j]) for i in range(rank)]
    rows = []
    for j in sorted(set(range(width)) - set(pivots)):
        row = [fmpq(i == j) for i in range(width)]
        for i, pivot in enumerate(pivots):
            row[pivot] = -reduced[i, j]
        rows.append(row)
    return rows


def intersection(first, second, width):
    if not first or not second:
        return []
    normals = kernel_rows(fmpq_mat(first)) + kernel_rows(fmpq_mat(second))
    if not normals:
        return [[fmpq(i == j) for j in range(width)] for i in range(width)]
    return kernel_rows(fmpq_mat(normals))


def revealed_planes(rows, n):
    m = n // 2
    matrices = [fmpq_mat(n, n, row) for row in rows]

    def member(t):
        result = matrices[0]
        for j, matrix in enumerate(matrices[1:], 1):
            result = result + t**j * matrix
        return result

    for t in range(1, n * (m - 1) + 2):
        a = member(t)
        if a.det():
            inverse = a.inv()
            break
    else:
        return []
    identity = fmpq_mat([[int(i == j) for j in range(n)] for i in range(n)])
    for t in range(1, comb(m, 2) * (m - 1) + 2):
        quotient = member(t) * inverse
        _, factors = quotient.charpoly().factor()
        if len(factors) != m or any(poly.degree() != 1 or e != 2 for poly, e in factors):
            continue
        planes = [kernel_rows(quotient + identity * (poly[0] / poly[1])) for poly, _ in factors]
        if all(len(plane) == 2 for plane in planes):
            return planes
    return []


def plane_minimum(plane, weights, prime):
    columns = fmpq_mat(plane).transpose()
    denominator = lcm(*(int(value.q) for row in columns.tolist() for value in row))
    _, change = fmpz_mat([[int(value * denominator) for value in row] for row in columns.tolist()]).hnf(
        transform=True
    )
    first, second = [[int(value) for value in row] for row in change.inv().transpose().tolist()[:2]]
    if not dot(first, weights) % prime:
        first, second = second, first
    first_label, second_label = dot(first, weights) % prime, dot(second, weights) % prime
    if first_label:
        ratio = second_label * pow(first_label, -1, prime) % prime
        second = [b - ratio * a for a, b in zip(first, second)]
        first = [prime * a for a in first]
    while True:
        if energy(first) > energy(second):
            first, second = second, first
        squared = energy(first)
        twice_cross = 2 * dot(first, second)
        if abs(twice_cross) <= squared:
            return tuple(first)
        nearest = (twice_cross + squared) // (2 * squared)
        second = [b - nearest * a for a, b in zip(first, second)]


def main():
    n, prime, omega = 8, 113, 35
    moduli = (131, 193)
    weights = [(pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)]
    assert pow(omega, n, prime) == prime - 1
    cap = min(map(energy, native_rows(prime, weights)))
    carry_cap = isqrt(cap * energy(weights)) // prime
    work = Counter()
    tapes = [transfer(weights, cap, modulus, work) for modulus in moduli]
    hits = []
    for grade in range(1, cap + 1):
        for carry in range(-carry_cap, carry_cap + 1):
            states = [(grade, carry * prime % modulus) for modulus in moduli]
            if any(state not in live for state, (live, _) in zip(states, tapes)):
                continue
            coarse = [anti_rows(live[state].words, n) for state, (live, _) in zip(states, tapes)]
            ranks = tuple(map(len, coarse))
            common = intersection(*coarse, n * n)
            work["compared_bins"] += 1
            if len(common) != n // 2 or min(ranks) <= n // 2:
                continue
            planes = revealed_planes(common, n)
            for plane in planes:
                word = plane_minimum(plane, weights, prime)
                assert dot(word, weights) % prime == 0
                if energy(word) <= grade:
                    counts = tuple(counts[state] for state, (_, counts) in zip(states, tapes))
                    hits.append((grade, carry, ranks, counts, word, len(planes)))
    assert hits
    grade, carry, ranks, counts, word, planes = min(hits)
    truth = SplitBall(prime, weights, cap)
    assert energy(word) == grade == min(energy(x) for x in truth.fiber(0, cap) if any(x))
    assert carry == -1 and ranks == (12, 12) and counts == (3, 3) and planes == 4
    print(f"n={n} p={prime} omega={omega} LLL_cap={cap} raw_target={carry * prime} moduli={moduli}")
    print(f"coarse_records={counts} ranks={ranks} intersection={n // 2} planes={planes}")
    print(f"minimum={grade} word={word} transfer_work={dict(work)}")


if __name__ == "__main__":
    main()
