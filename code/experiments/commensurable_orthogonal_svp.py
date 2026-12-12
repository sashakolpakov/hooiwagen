"""Exact quotient-label SVP and CVP for two incomparable cyclotomic lattices."""

from fractions import Fraction
from itertools import product


DEGREE = 4
PRIME = 17
ZERO = (0,) * DEGREE
U = tuple(Fraction(a, PRIME) for a in (12, -10, -3, -6))


def rotate(x):
    return (-x[-1], *x[:-1])


def orbit(x):
    columns = []
    for _ in range(DEGREE):
        columns.append(x)
        x = rotate(x)
    return columns


def combine(columns, coefficients):
    return tuple(sum(c * col[i] for col, c in zip(columns, coefficients))
                 for i in range(DEGREE))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def nearest_in_progression(target, residue, step):
    lower = residue + step * ((target - residue) // step)
    choices = [lower, lower + step]
    distance = min(abs(target - v) for v in choices)
    return [v for v in choices if abs(target - v) == distance]


def record(table, key, cost, words):
    best = table.get(key)
    if best is None or cost < best[0]:
        table[key] = (cost, words)
    elif cost == best[0]:
        best[1].update(words)


def solve(target, shortest=False):
    answers = {}
    coset_minima = []
    for k in range(PRIME):
        c = tuple(k * v for v in U)
        require_nonzero = shortest and k == 0
        table = {(0, False): (Fraction(0), {()})}
        for i in range(DEGREE):
            next_table = {}
            for label in range(PRIME):
                residue = label * pow(2**i, -1, PRIME) % PRIME
                choices = nearest_in_progression(target[i] - c[i], residue, PRIME)
                if require_nonzero and label == 0:
                    choices.extend((-PRIME, PRIME))
                for v in choices:
                    local = (c[i] + v - target[i]) ** 2
                    for (old_label, nonzero), (cost, prefixes) in table.items():
                        key = ((old_label + label) % PRIME,
                               require_nonzero and (nonzero or v != 0))
                        if key in next_table and next_table[key][0] < cost + local:
                            continue
                        record(next_table, key, cost + local, {x + (v,) for x in prefixes})
            table = next_table
        cost, offsets = table[0, require_nonzero]
        for x in offsets:
            assert sum(v * 2**i for i, v in enumerate(x)) % PRIME == 0
        words = {tuple(ci + xi for ci, xi in zip(c, x)) for x in offsets}
        record(answers, 0, cost, words)
        coset_minima.append(cost)
    return *answers[0], coset_minima


def gaussian_submodule_counts():
    """Independently count Gaussian-stable ordinary HNFs in Z[i]^2."""
    def diagonals(index, size):
        if size == 1:
            yield (index,)
            return
        for factor in range(1, index + 1):
            if index % factor == 0:
                for tail in diagonals(index // factor, size - 1):
                    yield (factor, *tail)

    def contains(columns, vector):
        residual = list(vector)
        for j in reversed(range(4)):
            quotient, remainder = divmod(residual[j], columns[j][j])
            if remainder:
                return False
            for i in range(j + 1):
                residual[i] -= quotient * columns[j][i]
        return True

    counts = []
    for index in range(1, 11):
        count = 0
        for diagonal in diagonals(index, 4):
            slots = [(i, j) for j in range(4) for i in range(j)]
            ranges = [range(diagonal[i]) for i, _ in slots]
            for entries in product(*ranges):
                columns = [[diagonal[j] if i == j else 0 for i in range(4)]
                           for j in range(4)]
                for (i, j), value in zip(slots, entries):
                    columns[j][i] = value
                if all(contains(columns, (-b, a, -d, c)) for a, b, c, d in columns):
                    count += 1
        counts.append(count)
    # 2 ramifies, 3 is inert, 5 splits. Each prime of norm Q contributes
    # 1 + Q + ... + Q^e at index Q^e in rank two.
    assert counts == [1, 3, 0, 7, 12, 0, 0, 15, 10, 36]
    print(f"Gaussian rank-two submodules at indices 1 through 10: {counts}")


def main():
    columns = orbit(U)
    assert [[dot(a, b) for b in columns] for a in columns] == [
        [int(i == j) for j in range(DEGREE)] for i in range(DEGREE)]
    # The norm of 2-zeta is 2^4+1, and evaluating at 2 is onto F_17.
    # Multiplication by u sends 2-bar(zeta) = 2+zeta^3 to 2-zeta.
    assert 2**DEGREE + 1 == PRIME
    assert combine(columns, (2, 0, 0, 1)) == (2, -1, 0, 0)
    assert len({k * U[0] % 1 for k in range(PRIME)}) == PRIME

    mu, words, cosets = solve(ZERO, shortest=True)
    expected = set(columns) | {tuple(-v for v in col) for col in columns}
    assert mu == 1 and words == expected and cosets[0] > mu
    assert all(any(v.denominator != 1 for v in word) for word in words)
    print(f"indices=({PRIME}, {PRIME}) minimum={mu} minimizers={len(words)} "
          f"minimizers_in_E=0 intersection_minimum={cosets[0]}")

    target = tuple(map(Fraction, ("5/3", "-7/4", "11/6", "1/2")))
    cost, nearest, _ = solve(target)
    coordinates = [dot(col, target) for col in columns]
    rounded = {combine(columns, coeffs) for coeffs in
               product(*(nearest_in_progression(v, 0, 1) for v in coordinates))}
    assert nearest == rounded and len(nearest) == 1
    point = next(iter(nearest))
    assert any(v.denominator != 1 for v in point)
    diff = tuple(a - b for a, b in zip(point, target))
    assert cost == dot(diff, diff)
    print(f"target={tuple(map(str, target))} squared_distance={cost} "
          f"closest={tuple(map(str, point))}")


if __name__ == "__main__":
    main()
    gaussian_submodule_counts()
