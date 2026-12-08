"""Exhaust small saturated planes and their packed split checks, at every grade.

Run from the repository root with python3 experiments/exact_grade_one_check.py.
Only the Python standard library and the neighboring integer-ball enumerator are used.
"""

from collections import defaultdict
from math import isqrt

from native_periodic_cost import integer_ball


def norm(word):
    return sum(x * x for x in word)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def rotate(word):
    return (-word[-1],) + word[:-1]


def ambient_size(dimension, cap):
    """Independently count the ball from the coefficients of the unary theta power."""
    counts = [1] + [0] * cap
    for _ in range(dimension):
        previous = counts
        counts = previous.copy()
        for value in range(1, isqrt(cap) + 1):
            energy = value * value
            for j in range(energy, cap + 1):
                counts[j] += 2 * previous[j - energy]
    return sum(counts)


def sum_plane(bound):
    """The integral graph (x,y,x+y); its source Gram has diagonal 2I."""
    for pair in integer_ball(8, bound):
        x, y = pair[:4], pair[4:]
        source_energy = 2 * (norm(x) + norm(y) + dot(x, y))
        if source_energy <= bound:
            yield source_energy, pair + tuple(a + b for a, b in zip(x, y))


def binomial_plane(bound):
    """The integral graph (y,(2-X)y); use its source Gram 6I-2(J+Jᵀ)."""
    for y in integer_ball(4, bound):
        jy = rotate(y)
        source_energy = 6 * norm(y) - 4 * dot(y, jy)
        if source_energy <= bound:
            yield source_energy, y + tuple(2 * a - b for a, b in zip(y, jy))


def gaussian_plane(bound):
    """The graph x=(1+i)y, z=x+y; projected x ranges over (1+i)Z[i]."""
    for y in integer_ball(2, bound):
        x = tuple(a + b for a, b in zip(y, rotate(y)))
        z = tuple(a + b for a, b in zip(x, y))
        yield norm(y), x + y + z


def packed_check(rows, n, cap, p, omega):
    """Pack integral polynomial rows and certify their norm bound on this ball."""
    assert all(p % divisor for divisor in range(2, isqrt(p) + 1))
    assert (p - 1) % (2 * n) == 0 and pow(omega, n, p) == p - 1
    # A negacyclic multiplier has operator norm at most its coefficient l1 norm.
    # Thus each residual row has squared norm at most row_bound times cap.
    row_bound = max(sum(sum(map(abs, f)) ** 2 for f in row) for row in rows)
    radix = 2 * isqrt(row_bound * cap) + 1
    powers = [radix**j for j in range(len(rows))]
    norm_bound = (cap * row_bound * sum(powers)**2) ** (n // 2)
    assert norm_bound < p
    weights = []
    for track in zip(*rows):
        weight = sum(power * sum(a * omega**k for k, a in enumerate(f))
                     for power, f in zip(powers, track))
        weights.append(weight % p)
    assert any(weights)
    return weights, radix, norm_bound


def run(name, n, bound, scale, p, omega, rows, source):
    cap = scale * bound
    weights, radix, norm_bound = packed_check(rows, n, cap, p, omega)
    expected = defaultdict(set)
    for grade, word in source(bound):
        assert norm(word) == scale * grade
        assert word not in expected[scale * grade]
        expected[scale * grade].add(word)

    # Exhaust every ambient integer vector. The only membership test on this
    # side is the single displayed modular dot product, not the source equations.
    evaluation = [w * pow(omega, j, p) % p for w in weights for j in range(n)]
    result = defaultdict(set)
    tested = 0
    for word in integer_ball(len(evaluation), cap):
        tested += 1
        if dot(word, evaluation) % p == 0:
            result[norm(word)].add(word)
    assert tested == ambient_size(len(evaluation), cap)

    counts = []
    for grade in range(cap + 1):
        shell = result[grade]
        assert shell == expected[grade], (name, grade, shell ^ expected[grade])
        assert not grade or len(shell) % (2 * n) == 0
        for word in shell:
            rotated = tuple(a for j in range(0, len(word), n)
                            for a in rotate(word[j:j + n]))
            assert rotated in shell
        counts.append(len(shell))
    print(f"{name}: n={n}, p={p}, omega={omega}, rows={len(rows)}, "
          f"weights={weights}, radix={radix}, norm bound={norm_bound}")
    print(f"  source cap={bound}, scale={scale}, full ambient words={tested}, "
          f"accepted={sum(counts)}, counts at grades 0..{cap}={counts}")


if __name__ == "__main__":
    run("sum plane", 4, 6, 1, 65537, 16,
        [((-1,), (-1,), (1,))], sum_plane)
    run("binomial plane", 4, 10, 1, 65537, 16,
        [((-2, 1), (1,))], binomial_plane)
    run("Gaussian two-row plane", 2, 2, 8, 40961,
        next(a for a in range(2, 40961) if a * a % 40961 == 40960),
        [((1,), (-1, -1), (0,)), ((-1,), (-1,), (1,))], gaussian_plane)
