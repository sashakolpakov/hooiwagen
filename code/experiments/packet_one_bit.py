"""Exact counts and rank control for one bit of the quadratic relative ratio."""

from functools import cache
from itertools import combinations, product

from flint import fmpz_poly


def mul(a, b, modulus):
    n = len(a)
    raw = fmpz_poly(list(a)) * fmpz_poly(list(b))
    return tuple(int(raw[i] - raw[i + n]) % modulus for i in range(n))


def move(a, exponent, modulus):
    result = [0] * len(a)
    for i, value in enumerate(a):
        wraps, j = divmod(i * exponent, len(a))
        result[j] = (-value if wraps % 2 else value) % modulus
    return tuple(result)


def physical(a, b):
    assert len(a) == len(b)
    n = 4 * len(a)
    result = [1] + [0] * (n - 1)
    result[1::4] = [2 * x for x in a]
    result[3::4] = [2 * x for x in b]
    return tuple(result)


def report(a, b):
    m = len(a)
    return sum(a[j] * b[(offset - j) % m] for j in range(m) for offset in (2, -6)) % 2


def direct_packet_bit(f):
    n = len(f)
    norm = mul(f, move(f, n + 1, 16), 16)
    num = mul(norm, norm, 16)
    den = mul(move(norm, 5, 16), move(norm, -3, 16), 16)
    assert den[0] % 4 == 1 and all(v % 4 == 0 for v in den[1:])
    inverse = tuple((2 * (j == 0) - value) % 16 for j, value in enumerate(den))
    chi = mul(num, inverse, 16)
    assert chi[60] in (0, 8)
    return chi[60] // 8


def matching_rank(m):
    rows = [(1 << ((2 - j) % m)) ^ (1 << ((-6 - j) % m)) for j in range(m)]
    end = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in end:
                end[pivot] = row
                break
            row ^= end[pivot]
    return len(end)


def constant_grade_cube(m, dimension):
    offsets = (2, -6)

    def neighbors(i):
        return {(c - i) % m for c in offsets}

    chosen_left, chosen_right = [], []
    for i in range(m):
        j = (2 - i) % m
        if any(a in neighbors(j) for a in chosen_left):
            continue
        if any(b in neighbors(i) for b in chosen_right):
            continue
        chosen_left.append(i)
        chosen_right.append(j)
        if len(chosen_left) == dimension:
            break
    assert len(chosen_left) == dimension

    blocked_left = set.union(*(neighbors(j) for j in chosen_right))
    left_buddies = [i for i in range(m) if i not in blocked_left][:dimension]
    blocked_right = set.union(*(neighbors(i) for i in chosen_left + left_buddies))
    right_buddies = [j for j in range(m) if j not in blocked_right][:dimension]
    assert len(left_buddies) == len(right_buddies) == dimension

    def encode(bits, active, buddy):
        result = [0] * m
        for b, i, j in zip(bits, active, buddy):
            result[i] = b
            result[j] = 1 - b
        return tuple(result)

    for x in product((0, 1), repeat=dimension):
        for y in product((0, 1), repeat=dimension):
            a = encode(x, chosen_left, left_buddies)
            b = encode(y, chosen_right, right_buddies)
            f = physical(a, b)
            assert sum(z * z for z in f) == 1 + 8 * dimension
            assert report(a, b) == direct_packet_bit(f) == sum(i * j for i, j in zip(x, y)) % 2


def anchor_carry(word, target):
    """Verify the unique cyclic binary carry after a written negacyclic shift."""
    modulus = 2 ** len(word) + 1
    difference = sum(x * 2 ** i for i, x in enumerate(word)) - target
    carry, remainder = divmod(difference, modulus)
    assert remainder == 0
    target_digits = tuple((target >> i) & 1 for i in range(len(word)))
    if target == modulus - 1:
        target_digits = (-1,) + (0,) * (len(word) - 1)
        carry += 1
    boundary = -carry
    for d, z in zip(reversed(word), reversed(target_digits)):
        carry = 2 * carry - d + z
        assert abs(carry) <= 4
    assert carry == boundary


def fixed_degree_signed_binary(m, weight):
    for support in combinations(range(m), weight):
        for signs in product((-1, 1), repeat=weight):
            word = [0] * m
            for i, s in zip(support, signs):
                word[i] = s
            yield sum(s * 2 ** i for i, s in enumerate(word)), tuple(word)


@cache
def carry_decode(m, score, weight):
    """Exact signed binary digit paths at a written energy and integer target."""
    if m == 0:
        return ((),) if score == 0 and weight == 0 else ()
    if abs(score) > 2 ** m - 1 or weight < 0 or weight > m:
        return ()
    digits = (-1, 1) if score % 2 else (0,)
    result = []
    for digit in digits:
        for suffix in carry_decode(m - 1, (score - digit) // 2, weight - abs(digit)):
            result.append((digit,) + suffix)
    return tuple(result)


def count_braid_fixture(grade):
    m, p, omega = 16, 65_537, 4938
    n, p0 = 4 * m, 2 ** m + 1
    assert p == p0
    assert pow(omega, 4, p) == 2 and pow(omega, n, p) == p - 1
    theta = pow(omega, 2, p)
    radical = 2 ** (m // 4) - 2 ** (3 * m // 4)
    epsilon = 1 if theta == radical % p else -1
    assert theta == epsilon * radical % p
    r = -pow(2 * omega, -1, p) % p
    mask = 2 ** m - 1
    rows = []
    tested = 0
    # Use the cheaper finite specialization: fix the lower-energy arm and
    # solve the other arm with a real signed-carry decoder. The second case
    # is strict to avoid duplicate balanced-arm records.
    for fixed_a in (False, True):
        for small in range(grade // 2 + 1):
            large = grade - small
            if fixed_a and large <= grade // 2:
                continue
            for score, chosen in fixed_degree_signed_binary(m, small):
                target = (r - score) * pow(theta, -1, p) if fixed_a else r - theta * score
                residue = target % p
                for lift in (residue - p, residue):
                    if abs(lift) > mask:
                        continue
                    tested += 1
                    for other in carry_decode(m, lift, large):
                        a, b = (chosen, other) if fixed_a else (other, chosen)
                        f = physical(a, b)
                        assert sum(x * pow(omega, j, p) for j, x in enumerate(f)) % p == 0
                        assert sum(x * x for x in f) == 1 + 4 * grade
                        bit = report(a, b)
                        assert bit == direct_packet_bit(f)
                        shifted = mul(
                            b, tuple(epsilon * ((i == m // 4) - (i == 3 * m // 4))
                                     for i in range(m)), 100)
                        signed = tuple(x if x < 50 else x - 100 for x in shifted)
                        c = tuple(x + y for x, y in zip(a, signed))
                        anchor_carry(c, r)
                        score_a = sum(x * 2 ** j for j, x in enumerate(a))
                        rows.append((a, b, bit, score_a))
    assert len(set(rows)) == len(rows)
    return rows, tested


def compare_braid_fixture():
    source = [count_braid_fixture(k) for k in range(7)]
    assert [len(rows) for rows, _ in source] == [0, 0, 0, 0, 0, 10, 309]
    for k in (5, 6):
        rows, targets = source[k]
        counts = tuple(sum(row[2] == bit for row in rows) for bit in (0, 1))
        interval = [row for row in rows if -8192 <= row[3] <= 8192]
        split = tuple(sum(row[2] == bit for row in interval) for bit in (0, 1))
        print(f"hard prime n=64 p=65537 grade={1+4*k} signed_counts={counts} "
              f"interval_A=[-8192,8192] interval_signed_counts={split} raw_targets={targets}")
    p, omega = 65_537, 4938
    assert (1 + pow(omega, 14, p) - pow(omega, 46, p)) % p == 0
    assert all(pow(omega, j, p) not in (1, p - 1) for j in range(1, 64))
    print("true unrestricted grade=3 is outside the supplied affine parity profile")


def audit_no_word_through_four(n, p, omega):
    values = [pow(omega, j, p) for j in range(n)]
    assert all(value not in (1, p - 1) for value in values[1:])
    pairs = {}
    for i, j in combinations(range(n), 2):
        for a, b in product((-1, 1), repeat=2):
            score = (a * values[i] + b * values[j]) % p
            pairs.setdefault(score, []).append(frozenset((i, j)))
    assert 0 not in pairs
    for i, value in enumerate(values):
        for a in (-1, 1):
            assert all(i in pair for pair in pairs.get(-a * value % p, ()))
    assert all(left & right
               for score, lefts in pairs.items()
               for left in lefts
               for right in pairs.get(-score % p, ()))


def large_order_fixture():
    n, p, omega = 64, 67_280_421_310_721, 2
    m = n // 2
    cofactor, rem = divmod(2 ** n + 1, p)
    assert rem == 0 and cofactor == 274_177
    assert pow(omega, n, p) == p - 1
    magnitude = 4 * (4 ** m - 1) // 3
    lo = -((-1 + magnitude) // p)
    hi = (1 + magnitude) // p
    start = lo + ((pow(p, -1, 4) - lo) % 4)
    counts = [0, 0]
    grades = []
    trials = 0
    for multiplier in range(start, hi + 1, 4):
        trials += 1
        score, rem = divmod(multiplier * p - 1, 4)
        assert rem == 0
        c = []
        for _ in range(m):
            score, digit = divmod(score, 4)
            if digit == 2:
                break
            if digit == 3:
                score += 1
                digit = -1
            c.append(digit)
        if len(c) != m or score:
            continue
        a, b = c[::2], c[1::2]
        f = physical(a, b)
        assert sum(x * pow(omega, j, p) for j, x in enumerate(f)) % p == 0
        bit = report(a, b)
        assert bit == direct_packet_bit(f)
        counts[bit] += 1
        grades.append((sum(x*x for x in f), bit))
    assert counts == [46, 54]
    assert sorted(grades)[:3] == [(5, 0), (57, 0), (61, 1)]
    audit_no_word_through_four(n, p, omega)
    print(f"small integer base n={n} p={p} cofactor={cofactor} "
          f"tested_multiples={trials} signed_counts={tuple(counts)} true_minimum=5")


if __name__ == "__main__":
    assert matching_rank(16) == 8
    constant_grade_cube(16, 3)
    print("rank_n64 full_physical_signed_flattening=256 exact_grade_25_submatrix=8")
    compare_braid_fixture()
    large_order_fixture()
