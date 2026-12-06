"""Find a native shortest word using bounded Galois products and split prime digits.

The default audit compares the input-only search with direct enumeration in degree 16.
Product balls are enumerated by a meet-in-the-middle join; their size is charged.
"""
from collections import Counter, defaultdict
from math import isqrt


def energy(word):
    return sum(a * a for a in word)


def evaluate(word, root, modulus):
    value = 0
    for digit in reversed(word):
        value = (value * root + digit) % modulus
    return value


def multiply(left, right):
    n = len(left)
    out = [0] * n
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            exponent = i + j
            out[exponent % n] += a * b if exponent < n else -a * b
    return tuple(out)


def automorphism(word, exponent):
    n = len(word)
    out = [0] * n
    for i, digit in enumerate(word):
        at = i * exponent % (2 * n)
        out[at % n] = digit if at < n else -digit
    return tuple(out)


def ball(dimension, cap):
    if dimension == 0:
        yield (), 0
        return
    for digit in range(-isqrt(cap), isqrt(cap) + 1):
        square = digit * digit
        for tail, tail_energy in ball(dimension - 1, cap - square):
            yield (digit,) + tail, square + tail_energy


def root_cycles(n, p, omega, exponent):
    cycles = []
    for start in (omega, pow(omega, -1, p)):
        cycle = [start]
        for _ in range(n // 2 - 1):
            cycle.append(pow(cycle[-1], exponent, p))
        assert pow(cycle[-1], exponent, p) == start
        cycles.append(cycle)
    assert len(set(cycles[0] + cycles[1])) == n
    return cycles


def additive_key(part, offset, roots, p):
    values = tuple(pow(root, offset, p) * evaluate(part, root, p) % p for root in roots)
    parity = tuple(sum(part[(residue - offset) % 4::4]) % 2 for residue in (1, 3))
    return values + parity


def candidates(n, p, cycles, cap, stats):
    """Join on the two prime residues and the two necessary dyadic parities."""
    roots = (cycles[0][0], cycles[0][-1])
    half = n // 2
    rows = list(ball(half, cap))
    stats["half_words_per_side"] += len(rows)
    right = defaultdict(lambda: defaultdict(list))
    for word, cost in rows:
        right[additive_key(word, half, roots, p)][cost].append(word)
    for word, cost in rows:
        r0, r1, b0, b1 = additive_key(word, 0, roots, p)
        for tail_cost, tails in right.get(((-r0) % p, (-r1) % p, b0, b1), {}).items():
            if 0 < cost + tail_cost <= cap:
                for tail in tails:
                    stats["additive_matches"] += 1
                    yield word + tail


def leading_digit(word, root, p):
    """Evaluate at the unique p-adic root above root until the first nonzero digit."""
    n = len(word)
    modulus = p
    valuation = 0
    inv_derivative = pow(n * pow(root, n - 1, p), -1, p)
    while True:
        value = evaluate(word, root, modulus)
        if value:
            return valuation, value // (modulus // p)
        residual = (pow(root, n, modulus * p) + 1) // modulus
        root += modulus * (-residual * inv_derivative % p)
        modulus *= p
        valuation += 1


def parity_profiles(word, cycles, p):
    """Recover the four one-dimensional projective blocks in split evaluations."""
    profiles = []
    for cycle in cycles:
        data = [leading_digit(word, root, p) for root in cycle]
        m = len(cycle)
        for side in (0, 1):
            valuation, unit = 0, 1
            entries = []
            for i in range(side, m, 2):
                entries.append((cycle[i], valuation, unit))
                next_index = (i + 1) % m
                valuation += data[next_index][0] - data[i][0]
                unit = unit * data[next_index][1] * pow(data[i][1], -1, p) % p
            if valuation != 0 or unit != 1:
                return []
            minimum = min(v for _, v, _ in entries)
            profiles.append([(root, u) for root, v, u in entries if v == minimum])
    return profiles


def systematic(rows, p):
    pivot_columns = []
    for column in range(len(rows[0])):
        rank = len(pivot_columns)
        pivot = next((j for j in range(rank, len(rows)) if rows[j][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        scale = pow(rows[rank][column], -1, p)
        rows[rank] = [v * scale % p for v in rows[rank]]
        for j, row in enumerate(rows):
            if j != rank:
                coefficient = row[column]
                rows[j] = [(a - coefficient * b) % p for a, b in zip(row, rows[rank])]
        pivot_columns.append(column)
        if len(pivot_columns) == len(rows):
            break
    assert len(pivot_columns) == len(rows)
    return rows


def lifts(word, cycles, exponent, p, cap, stats):
    n = len(word)
    profiles = parity_profiles(word, cycles, p)
    if not profiles:
        return set()
    stats["unit_cycle_matches"] += 1
    inv_n = pow(n, -1, p)
    rows = [[inv_n * sum(c * pow(root, -i, p) for root, c in part) % p
             for i in range(n)] for part in profiles]
    columns = list(zip(*systematic(rows, p)))
    hits = set()
    for pivots, _ in ball(4, cap):
        stats["pivot_tuples"] += 1
        f = tuple((sum(a * b for a, b in zip(pivots, col)) + p // 2) % p
                  - p // 2 for col in columns)
        if (0 < energy(f) <= cap and evaluate(f, cycles[0][0], p) == 0
                and multiply(f, automorphism(f, exponent)) == word):
            hits.add(f)
    return hits


def solve(n, p, omega, maximum):
    assert n >= 8 and n & (n - 1) == 0 and pow(omega, n, p) == p - 1
    assert p > 2 * isqrt(maximum)
    ledger = []
    for cap in range(1, maximum + 1):
        hits, stats = set(), Counter()
        # Inverse generators give conjugate products with equal energies.
        for u in range(1, n // 4, 2):
            exponent = pow(5, u, 2 * n)
            cycles = root_cycles(n, p, omega, exponent)
            for z in candidates(n, p, cycles, cap * cap, stats):
                hits.update(lifts(z, cycles, exponent, p, cap, stats))
        ledger.append(dict(stats))
        if hits:
            return hits, ledger
    return set(), ledger


def replay():
    n, p, omega = 16, 97, 19
    found, ledger = solve(n, p, omega, 3)
    direct = {f for f, q in ball(n, 3) if q and evaluate(f, omega, p) == 0}
    assert found == direct and len(found) == 64 and {energy(f) for f in found} == {3}
    z_costs = Counter(energy(multiply(f, automorphism(f, 5))) for f in found)
    assert set(z_costs) == {9, 11}

    # With this generator the complete additive projection admits a shorter false key.
    cycles = root_cycles(n, p, omega, 5)
    false_word = (0, 0, 0, -1, -1, 0, 0, 0, -1, 0, 1, 1, -1, 0, 1, 0)
    assert additive_key(false_word, 0, (cycles[0][0], cycles[0][-1]), p) == (0, 0, 0, 0)
    assert energy(false_word) == 7 and not parity_profiles(false_word, cycles, p)
    assert not any(candidates(n, p, cycles, 6, Counter()))

    print("native triple", (n, p, omega), "first positive squared norm", 3)
    for cap, counts in enumerate(ledger, 1):
        print("physical cap", cap, "product cap", cap * cap, counts)
    print("all minimum words", len(found), "example", min(found))
    print("fixed-generator product energies", dict(sorted(z_costs.items())))


def repeated_zero_replay():
    n, p, omega = 8, 17, 3
    base = (-1, -1, 0, 0, -1, 0, 0, 0)
    for shift in (1, 5, 9, 15):
        f = multiply(base, automorphism(base, shift))
        bound = energy(f)
        direct = [x for x, q in ball(n, bound) if q and evaluate(x, omega, p) == 0]
        for exponent in (5, 13):
            cycles = root_cycles(n, p, omega, exponent)
            z = multiply(f, automorphism(f, exponent))
            expected = {x for x in direct if multiply(x, automorphism(x, exponent)) == z}
            assert f in expected and lifts(z, cycles, exponent, p, bound, Counter()) == expected
    print("eight repeated or additional prime-zero checks passed")


if __name__ == "__main__":
    replay()
    repeated_zero_replay()
