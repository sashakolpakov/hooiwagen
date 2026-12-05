"""Compare a literal two-prime-row repair gate to a pinned single-row source."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb, isqrt


def center_binary_transfer(
    n, grade, first, second, prefix=(), two_rows=False, shared=False
):
    """Count actual parent/difference records at all grades through the cap."""
    width = 2 if two_rows else 1
    caps = (1,) * width
    work = Counter()
    out = Counter()
    sites = []
    for i in range(n):
        digits = (
            (prefix[i],) if i < len(prefix) else range(-isqrt(grade), isqrt(grade) + 1)
        )
        choices = []
        for f in digits:
            local = [
                (-1, 0, 1) if i in packet and f % 2 else (0,)
                for packet in (first, second)[:width]
            ]
            for repairs in product(*local):
                choices.append((f, repairs, tuple(f + d for d in repairs)))
        sites.append(choices)

    # |sum g_i 2^i| < (1+sqrt(grade)) * (2^n+1).
    windings = range(-isqrt(grade) - 1, isqrt(grade) + 2)
    terminals = (
        ((t,) * width for t in windings) if shared else product(windings, repeat=width)
    )
    for terminal in terminals:
        table = {(tuple(-x for x in terminal), 0, (0,) * width): 1}
        for row in sites:
            following = Counter()
            for (carry, energy, used), count in table.items():
                for f, repairs, corrected in row:
                    work["transition tests"] += 1
                    h = energy + f * f
                    e = tuple(t + d * d for t, d in zip(used, repairs))
                    if h > grade or any(t > cap for t, cap in zip(e, caps)):
                        continue
                    bits = tuple(x + y for x, y in zip(carry, corrected))
                    if any(t % 2 for t in bits):
                        continue
                    following[tuple(t // 2 for t in bits), h, e] += count
            table = following
            work["stored state visits"] += len(table)
        for (carry, energy, used), count in table.items():
            if carry == terminal and energy:
                out[energy, used[0]] += count
    return out, work


def first_repair_graph(n, grade, first):
    digits = range(-isqrt(grade), isqrt(grade) + 1)
    starts = {(-w, w, 0, 0) for w in range(-isqrt(grade) - 1, isqrt(grade) + 2)}
    states = starts
    layers = []
    for i in range(n):
        edges = []
        following = set()
        for state in sorted(states):
            carry, winding, energy, used = state
            for f in digits:
                q = energy + f * f
                if q > grade:
                    continue
                repairs = (-1, 0, 1) if i in first and f % 2 else (0,)
                for repair in repairs:
                    cost = used + repair * repair
                    twice = carry + f + repair
                    if cost > 1 or twice % 2:
                        continue
                    target = (twice // 2, winding, q, cost)
                    edges.append((state, target, f << i))
                    following.add(target)
        layers.append(edges)
        states = following
    stops = {v for v in states if v[0] == v[1] and v[2] == grade}
    return starts, layers, stops


def finite_alphabet(graph, prime, cap):
    starts, layers, stops = graph
    states = {v: {0} for v in starts}
    limit = cap + 1
    for edges in layers:
        following = {}
        for src, dst, add in edges:
            if src not in states:
                continue
            values = following.setdefault(dst, set())
            if len(values) == limit:
                continue
            for key in sorted(states[src]):
                values.add((key + add) % prime)
                if len(values) == limit:
                    break
        states = following
    out = set()
    for target in stops:
        out.update(states.get(target, ()))
        if len(out) >= limit:
            return None
    return out


def multiply(left, right, modulus):
    output = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            output[i + j] = (output[i + j] + a * b) % modulus
    return output


def lift_boolean(selector, modulus, exponent):
    other = [1 - selector[0], *(-x for x in selector[1:])]
    degree = 2 * exponent - 1
    powers, complements = [[1]], [[1]]
    for _ in range(degree):
        powers.append(multiply(powers[-1], selector, modulus))
        complements.append(multiply(complements[-1], other, modulus))
    polynomial = [0] * (degree * (len(selector) - 1) + 1)
    for j in range(exponent, degree + 1):
        term = multiply(powers[j], complements[degree - j], modulus)
        for i, x in enumerate(term):
            polynomial[i] = (polynomial[i] + comb(degree, j) * x) % modulus
    return polynomial


def native_indicator(alphabet, prime, exponent):
    if 0 not in alphabet:
        return [0]
    modulus = prime**exponent
    lagrange = [1]
    for root in sorted(alphabet - {0}):
        lagrange = multiply(lagrange, [1, pow(-root, -1, prime)], modulus)
    return lift_boolean(lagrange, modulus, exponent)


def moments(graph, degree, modulus, initial_weight=1):
    starts, layers, stops = graph
    states = {v: [initial_weight] + [0] * degree for v in starts}
    binomials = [[comb(j, k) for k in range(j + 1)] for j in range(degree + 1)]
    power_table = {}
    work = Counter()
    for edges in layers:
        following = {}
        for src, dst, step in edges:
            if src not in states:
                continue
            if step not in power_table:
                power_table[step] = [pow(step, j, modulus) for j in range(degree + 1)]
            powers = power_table[step]
            source = states[src]
            target = following.setdefault(dst, [0] * (degree + 1))
            for j in range(degree + 1):
                value = sum(
                    binomials[j][k] * powers[j - k] * source[k] for k in range(j + 1)
                )
                target[j] = (target[j] + value) % modulus
            work["moment layer edges"] += 1
        states = following
    return [
        sum(states[v][j] for v in stops if v in states) % modulus
        for j in range(degree + 1)
    ], work


def count_by_moments(graph, coefficients, modulus, initial_weight=1):
    row, work = moments(graph, len(coefficients) - 1, modulus, initial_weight)
    return sum(a * b for a, b in zip(coefficients, row)) % modulus, work


def solve_inverse(points, degree, prime):
    powers = [(i, j) for i in range(degree + 1) for j in range(degree + 1 - i)]
    pivots = {}
    for x, y in sorted(points):
        row = [pow(x, i + 2, prime) * pow(y, j, prime) % prime for i, j in powers] + [
            (-x) % prime
        ]
        for k, q in sorted(pivots.items()):
            if row[k]:
                factor = row[k]
                row = [(a - factor * b) % prime for a, b in zip(row, q)]
        pivot = next((k for k, a in enumerate(row[:-1]) if a), None)
        if pivot is None:
            if row[-1]:
                return None
        else:
            factor = pow(row[pivot], -1, prime)
            pivots[pivot] = [a * factor % prime for a in row]
    coefficients = [0] * len(powers)
    for k, row in sorted(pivots.items(), reverse=True):
        coefficients[k] = (
            row[-1] - sum(a * b for a, b in zip(row[:-1], coefficients))
        ) % prime
    return {ij: a for ij, a in zip(powers, coefficients) if a}


def rotated_control(n, cap, prime):
    graph = first_repair_graph(n, cap, {0})
    alphabet = finite_alphabet(graph, prime, 3)
    assert alphabet == {0, 1, prime - 1}
    rotations = [pow(2, j, prime) for j in range(2 * n)]
    points = {(s * u % prime, pow(u, -1, prime)) for s in alphabet for u in rotations}
    assert len({x for x, _ in points}) == 2 * n + 1
    assert solve_inverse(points, 2, prime) is None
    inverse = solve_inverse(points, 3, prime)
    assert inverse is not None
    exponent, modulus = 2, prime**2
    selectors = []
    for u in rotations:
        coefficients = [1] + [0] * max(i + 1 for i, _ in inverse)
        for (i, j), k in inverse.items():
            coefficients[i + 1] += k * pow(u, i + 1 - j, prime)
            coefficients[i + 1] %= prime
        selectors.append(lift_boolean(coefficients, modulus, exponent))
    degree = max(map(len, selectors)) - 1
    row, work = moments(graph, degree, modulus)
    values = [
        sum(a * b for a, b in zip(row, selector)) % modulus for selector in selectors
    ]
    assert values == [2 * n] * len(rotations)
    print(
        "Rotation-conditioned inverse",
        inverse,
        "actual scalar alphabet",
        2 * n + 1,
        "largest moment degree",
        degree,
        "native histories",
        sum(values),
        dict(work),
    )


def unrank_native(n, grade, count, rank):
    prefix = ()
    for _ in range(n):
        for digit in range(-isqrt(grade), isqrt(grade) + 1):
            trial = (*prefix, digit)
            pop = count(trial)
            if rank < pop:
                prefix = trial
                break
            rank -= pop
        else:
            raise AssertionError("outside the counted shell")
    assert rank == 0
    return prefix


def controls():
    n, cap = 16, 5
    modulus = (1 << n) + 1
    first = frozenset(range(0, n, 2))
    other = frozenset(range(1, n, 2))
    overlapping = other | {0}
    first_only, solo_work = center_binary_transfer(n, cap, first, other)
    direct, direct_work = center_binary_transfer(n, cap, first, other, two_rows=True)
    shared, shared_work = center_binary_transfer(
        n, cap, first, other, two_rows=True, shared=True
    )
    pinned, pinned_work = center_binary_transfer(n, cap, first & other, other)
    assert direct == shared == pinned == {(cap, 0): 2 * n}
    assert any(correction for _, correction in first_only)
    print("First repaired chart", dict(sorted(first_only.items())), dict(solo_work))
    print("Two exact disjoint repairs", dict(direct), dict(direct_work))
    print("Two repair rows with shared winding", dict(shared_work))
    print("Single row with physical pins", dict(pinned), dict(pinned_work))
    overlap, overlap_work = center_binary_transfer(
        n, cap, first, overlapping, two_rows=True
    )
    collapsed, collapsed_work = center_binary_transfer(
        n, cap, first & overlapping, other
    )
    assert overlap == collapsed
    assert any(correction for _, correction in overlap)
    print(
        "Overlap gate",
        dict(sorted(overlap.items())),
        dict(overlap_work),
        dict(collapsed_work),
    )

    graph = first_repair_graph(n, cap, first)
    assert finite_alphabet(graph, modulus, 3) is None
    alphabet = finite_alphabet(graph, modulus, 32)
    assert alphabet is not None and 0 in alphabet
    assert all(
        s in {0} | {sign * (1 << i) % modulus for i in first for sign in (-1, 1)}
        for s in alphabet
    )
    exponent = 2
    selector = native_indicator(alphabet, modulus, exponent)
    high_modulus = modulus**exponent
    assert modulus * sum(first_only.values()) < high_modulus
    exact, work = count_by_moments(graph, selector, high_modulus)
    weighted, _ = count_by_moments(graph, selector, high_modulus, modulus)
    assert exact == 2 * n and weighted == exact * modulus
    print(
        "Hidden correction alphabet",
        len(alphabet),
        "selector degree",
        len(selector) - 1,
        "native count",
        exact,
        "weighted divisible count",
        weighted,
        dict(work),
    )
    for prefix in ((2,), (0, -2), (1, -2), (0, 0, 0), (0, 0, 0, 1)):
        starts, layers, stops = graph
        restricted = (
            starts,
            [
                [
                    edge
                    for edge in layer
                    if i >= len(prefix) or edge[2] == prefix[i] << i
                ]
                for i, layer in enumerate(layers)
            ],
            stops,
        )
        actual, _ = count_by_moments(restricted, selector, high_modulus)
        reference, _ = center_binary_transfer(n, cap, first & other, other, prefix)
        assert actual == reference[cap, 0]
    rotated_control(n, cap, modulus)

    prefix_work = Counter()

    @cache
    def count(prefix):
        table, work = center_binary_transfer(n, cap, first & other, other, prefix)
        prefix_work.update(work)
        return table[cap, 0]

    words = [unrank_native(n, cap, count, rank) for rank in range(2 * n)]
    expected = set()
    for i in range(n):
        for s in (-1, 1):
            word = [0] * n
            word[i], word[(i + 1) % n] = -2 * s, s if i + 1 < n else -s
            expected.add(tuple(word))
    assert set(words) == expected and len(words) == len(expected)
    for word in words:
        assert sum(c * c for c in word) == cap
        assert sum(c << i for i, c in enumerate(word)) % modulus == 0
    print(
        "Exact canonical word unranking",
        len(words),
        count.cache_info(),
        dict(prefix_work),
    )

    # Two above-first-shell accepting repairs of a foreign physical parent.
    f, d1, d2 = [0] * n, [0] * n, [0] * n
    f[0], f[1], f[-1] = -2, 1, 4
    d1[0], d2[1] = 2, 1

    def evaluation(word):
        return sum(a << i for i, a in enumerate(word)) % modulus

    def weight(word):
        return sum(a * a for a in word)

    assert evaluation(f) != 0
    assert all(evaluation(x + y for x, y in zip(f, d)) == 0 for d in (d1, d2))
    delta = [a - b for a, b in zip(d1, d2)]
    assert evaluation(delta) == 0 and weight(delta) == 5 < weight(f) == 21
    for correction in (d1, d2):
        left = [0] * n
        left[0], left[1], left[-1] = (-2, 0, 2) if correction is d1 else (-1, 0, 2)
        lifted = [a + b for a, b in zip(left, correction)]
        for side in (left, lifted):
            right = [a - b for a, b in zip(f, side)]
            assert max(weight(side), weight(right)) <= 11
    print(
        "Above-grade accepting foreign parent",
        weight(f),
        "certified native difference",
        weight(delta),
    )


if __name__ == "__main__":
    controls()
