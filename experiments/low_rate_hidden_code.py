"""Run with python3 experiments/low_rate_hidden_code.py (standard library).

Checks coefficient-chart decoding. The comparison enumerates every message and
all feasible integer lifts by coordinate recursion. No quantum chart is supplied
by this program. Energies are squared coefficient lengths.
"""

from itertools import product
from math import isqrt
from random import Random


def independent_positions(columns, positions, p):
    rows = {}
    chosen = []
    k = len(columns[0])
    for j in positions:
        v = list(columns[j])
        for pivot, existing in sorted(rows.items()):
            f = v[pivot]
            v = [(a - f * b) % p for a, b in zip(v, existing)]
        pivot = next((i for i, a in enumerate(v) if a % p), None)
        if pivot is None:
            continue
        scale = pow(v[pivot], -1, p)
        rows[pivot] = [a * scale % p for a in v]
        chosen.append(j)
        if len(chosen) == k:
            break
    return chosen


def disjoint_bases(columns, p):
    remaining = list(range(len(columns)))
    bases = []
    while len(remaining) >= len(columns[0]):
        chosen = independent_positions(columns, remaining, p)
        if len(chosen) < len(columns[0]):
            break
        bases.append(chosen)
        used = set(chosen)
        remaining = [j for j in remaining if j not in used]
    return bases


def inverse(rows, p):
    n = len(rows)
    a = [list(r) + [int(i == j) for j in range(n)] for i, r in enumerate(rows)]
    for j in range(n):
        i = next(i for i in range(j, n) if a[i][j] % p)
        a[j], a[i] = a[i], a[j]
        scale = pow(a[j][j], -1, p)
        a[j] = [c * scale % p for c in a[j]]
        for i in range(n):
            if i != j:
                f = a[i][j]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[j])]
    return [r[n:] for r in a]


def integer_ball(dimension, cap):
    if dimension == 0:
        yield ()
        return
    bound = isqrt(cap)
    for a in range(-bound, bound + 1):
        for tail in integer_ball(dimension - 1, cap - a * a):
            yield (a,) + tail


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def centered(a, p):
    return (a + p // 2) % p - p // 2


def shifted_lifts(message, columns, p):
    """Each changed position costs at least p^2/4 in a noncentered lift."""
    v = tuple(centered(dot(message, col), p) for col in columns)
    cap = p * p
    cost = dot(v, v)
    if cost > cap:
        return
    yield v
    changes = {}
    for j, a in enumerate(v):
        accepted = []
        for delta in (-p, p):
            extra = (a + delta) ** 2 - a * a
            if cost + extra <= cap:
                accepted.append((delta, extra))
        if accepted:
            changes[j] = accepted
    sites = list(changes)
    word = list(v)

    def change(start, remaining_sites, slack):
        if not remaining_sites:
            return
        for h in range(start, len(sites)):
            j = sites[h]
            for delta, extra in changes[j]:
                if extra <= slack:
                    word[j] += delta
                    yield tuple(word)
                    yield from change(h + 1, remaining_sites - 1, slack - extra)
                    word[j] -= delta

    yield from change(0, 4, cap - cost)


def interpolated_ball(columns, p):
    bases = disjoint_bases(columns, p)
    assert bases
    k = len(columns[0])
    cap = p * p // len(bases)
    restrictions = list(integer_ball(k, cap))
    messages = set()
    for B in bases:
        reconstruction = inverse([columns[j] for j in B], p)
        for vals in restrictions:
            messages.add(tuple(dot(row, vals) % p for row in reconstruction))
    words = {w for a in messages for w in shifted_lifts(a, columns, p)}
    return words, len(bases), cap, len(restrictions), len(messages)


def comparison_ball(columns, p):
    """Price all messages independently and recurse over congruent integers."""
    k, n = len(columns[0]), len(columns)
    words = set()
    for a in product(range(p), repeat=k):
        residues = [dot(a, col) % p for col in columns]
        # A per-coordinate lower bound prunes the independent recursion.
        lower = [0] * (n + 1)
        for j in range(n - 1, -1, -1):
            r = residues[j]
            lower[j] = lower[j + 1] + min(r, p - r) ** 2
        if lower[0] > p * p:
            continue
        v = [0] * n

        def visit(j, slack):
            if j == n:
                words.add(tuple(v))
                return
            limit = isqrt(slack - lower[j + 1])
            r = residues[j]
            first = -limit + ((r + limit) % p)
            for b in range(first, limit + 1, p):
                v[j] = b
                visit(j + 1, slack - b * b)

        visit(0, p * p)
    return words


def check_case(label, columns, p, expect, rng):
    rng.shuffle(columns)
    columns = [tuple((sign * v) % p for v in col)
               for col, sign in zip(columns, rng.choices((-1, 1), k=len(columns)))]
    ball, bases, cap, restrictions, messages = interpolated_ball(columns, p)
    assert ball == comparison_ball(columns, p)
    costs = [dot(v, v) for v in ball if any(v)]
    mu = min(costs)
    assert mu == expect
    print(f"{label}: n={len(columns)}, k={len(columns[0])}, p={p}, "
          f"bases={bases}, restriction cap={cap}, trials/basis={restrictions}, "
          f"distinct messages={messages}, full ball={len(ball)}, "
          f"minimum={mu}, minimizers={costs.count(mu)}")


def main():
    rng = Random(88249)
    check_case("axes", [tuple(rng.randrange(7) for _ in range(3))
                        for _ in range(200)], 7, 49, rng)
    check_case("planted sparse word", [(1 if i % 4 == 0 else 0,) +
               tuple(rng.randrange(7) for _ in range(3)) for i in range(64)],
               7, 16, rng)
    check_case("noncentered lifts", [(3 if i < 4 else 0, rng.randrange(7))
               for i in range(20)], 7, 4, rng)
    check_case("binary ties", [(1,0), (1,0), (1,1), (0,1), (0,1), (0,0)],
               2, 3, rng)


if __name__ == "__main__":
    main()
