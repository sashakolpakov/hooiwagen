"""Exact filter-amplification replay on four copies of D8 (standard Python).

Run with python3 check_metric_amplification.py. The written basis is
X^j (1-X^4), 0 <= j < 32, in Z[X]/(X^32+1). Each coefficient block,
indexed by one residue class of exponents modulo four, has even sum.
"""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product


N = 32
BLOCKS = 4
BASE = N // BLOCKS
GUARD_WEIGHT = 5
FILTERS = [(0, 1, 2, 3), (0, 5, 10, 15)]


def rotate(vector, exponent):
    """Multiply by X^exponent in the negacyclic coefficient basis."""
    result = [0] * N
    for i, value in enumerate(vector):
        wraps, j = divmod(i + exponent, N)
        result[j] = -value if wraps % 2 else value
    return result


def filter_image(vector, exponents):
    return tuple(map(sum, zip(*(rotate(vector, j) for j in exponents))))


def make_gram(columns):
    images = [[v, *(filter_image(v, f) for f in FILTERS)] for v in columns]
    weights = [GUARD_WEIGHT, *([1] * len(FILTERS))]
    return [
        [sum(w * sum(a * b for a, b in zip(u, v))
             for w, u, v in zip(weights, left, right)) for right in images]
        for left in images
    ]


def check_mark(gram):
    """Check J^t G J = G entry by entry for the marked signed shift."""
    for i, j in product(range(N), repeat=2):
        sign = -1 if (i == N - 1) != (j == N - 1) else 1
        assert sign * gram[(i + 1) % N][(j + 1) % N] == gram[i][j]


def block_words():
    """All nonzero even-sum eight-tuples of squared norm at most five."""
    for support_size in (2, 4):
        for sites in combinations(range(BASE), support_size):
            for signs in product((-1, 1), repeat=support_size):
                v = [0] * BASE
                for i, sign in zip(sites, signs):
                    v[i] = sign
                yield v
    for i, value in product(range(BASE), (-2, 2)):
        v = [0] * BASE
        v[i] = value
        yield v


def written_block(v):
    """Invert 1-Y integrally on its image, checking the signs on wrap."""
    assert sum(v) % 2 == 0
    last = sum(v) // 2
    coefficients = [v[0] - last]
    for entry in v[1:]:
        coefficients.append(coefficients[-1] + entry)
    assert coefficients[-1] == last
    return coefficients


def place(v, block):
    return tuple((BLOCKS * i + block, a) for i, a in enumerate(v) if a)


def quadratic(gram, sparse):
    diagonal = sum(a * a * gram[i][i] for i, a in sparse)
    cross = sum(a * b * gram[i][j] for (i, a), (j, b) in combinations(sparse, 2))
    return diagonal + 2 * cross


def main():
    unit = [1] + [0] * (N - 1)
    generator = [int(j == 0) - int(j == BLOCKS) for j in range(N)]
    ambient = make_gram([rotate(unit, j) for j in range(N)])
    gram = make_gram([rotate(generator, j) for j in range(N)])
    check_mark(ambient)
    check_mark(gram)

    def price(physical, written):
        value = quadratic(gram, written)
        assert value == quadratic(ambient, physical)
        return value

    blocks = list(block_words())
    block_sizes = Counter(sum(a * a for a in v) for v in blocks)
    assert block_sizes == {2: 112, 4: 1136}
    pure, mixed = Counter(), Counter()
    roots = [[] for _ in range(BLOCKS)]
    pure_factor = GUARD_WEIGHT + sum(len(f) for f in FILTERS)
    for v in blocks:
        coefficients = written_block(v)
        energy = sum(a * a for a in v)
        for lane in range(BLOCKS):
            physical, written = place(v, lane), place(coefficients, lane)
            value = price(physical, written)
            assert value == pure_factor * energy
            pure[value] += 1
            if energy == 2:
                roots[lane].append((physical, written))

    for a, b in combinations(range(BLOCKS), 2):
        for (x, u), (y, v) in product(roots[a], roots[b]):
            mixed[price(x + y, u + v)] += 1

    shell = pure + mixed
    assert pure == {26: 448, 52: 4544}
    assert sum(mixed.values()) == 75264 and sum(shell.values()) == 80256
    assert min(shell) == 26 and shell[26] == 448
    assert min(mixed) == 32 and mixed[32] == 64
    # Outside the enumerated guard, q_perp is even and at least 6. Both
    # nonzero filters act injectively in Q[X]/(X^32+1) and preserve the
    # module, so each filter image of a nonzero word costs at least 2.
    outside_lower_bound = GUARD_WEIGHT * 6 + len(FILTERS) * min(block_sizes)
    assert outside_lower_bound > min(mixed)

    serialized = "\n".join(",".join(map(str, row)) for row in gram)
    print("32 x 32 integral filter Gram, signed-shift invariance verified")
    print("Gram SHA-256 (CSV rows, no trailing newline)", sha256(serialized.encode()).hexdigest())
    print("D8 block counts", dict(sorted(block_sizes.items())))
    print("Nonzero words at q_perp <= 5", sum(shell.values()))
    print("Pure histogram", dict(sorted(pure.items())))
    print("Mixed histogram", dict(sorted(mixed.items())))
    print("Global minimum and multiplicity", min(shell), shell[min(shell)])
    print("Global mixed minimum and multiplicity", min(mixed), mixed[min(mixed)])
    print("Lower bound outside the guard", outside_lower_bound)


if __name__ == "__main__":
    main()
