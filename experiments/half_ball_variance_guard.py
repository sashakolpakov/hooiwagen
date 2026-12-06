"""Recover a minimum by an exact signed moment test on two light marginals."""

from fractions import Fraction
from math import comb, isqrt, lcm

from joint_raw_target import brute_words


def translate(values, delta):
    return [
        sum(comb(j, k) * delta ** (j - k) * values[k] for k in range(j + 1))
        for j in range(len(values))
    ]


def marginal(row, grade, modulus, degree, prefix):
    n = len(row)
    start = [[1] + [0] * degree] + [[0] * (degree + 1) for _ in row]
    table = {(0, 0): start}
    for i, coefficient in enumerate(row):
        nxt = {}
        for (used, address), values in table.items():
            limit = isqrt(grade - used)
            digits = (prefix[i],) if i < len(prefix) else range(-limit, limit + 1)
            for d in digits:
                if abs(d) > limit:
                    continue
                shift = coefficient * d
                key = (used + d**2, (address + shift) % modulus)
                if key not in nxt:
                    nxt[key] = [[0] * (degree + 1) for _ in range(n + 1)]
                target = nxt[key]
                count = translate(values[0], shift)
                for j, amount in enumerate(count):
                    target[0][j] += amount
                    target[i + 1][j] += d * amount
                for k in range(1, i + 1):
                    for j, amount in enumerate(translate(values[k], shift)):
                        target[k][j] += amount
        table = nxt
    zero = [[0] * (degree + 1) for _ in range(n + 1)]
    return [table.get((grade, residue), zero) for residue in range(modulus)]


def difference_moments(left, right, shift, degree, modulus):
    shifted = translate(right, shift)
    moments = []
    for a in range(degree + 1):
        value = sum(
            (-1) ** j * comb(a, j) * left[a - j] * shifted[j] for j in range(a + 1)
        )
        quotient, remainder = divmod(value, modulus**a)
        assert remainder == 0
        moments.append(quotient)
    return moments


def gram(left, right, left_grade, right_grade, target, modulus, bound, order):
    # This replay uses unequal exact child grades, so no identical pair is present.
    assert left_grade != right_grade
    q = difference_moments(left[0], right[0], target, 2 * order + 2, modulus)
    dots = [0] * (2 * order + 1)
    for x, y in zip(left[1:], right[1:]):
        for j, amount in enumerate(
            difference_moments(x, y, target, 2 * order, modulus)
        ):
            dots[j] += amount
    signed = [
        (bound + 1 - left_grade - right_grade) * q[j] + 2 * dots[j] - bound * q[j + 2]
        for j in range(2 * order + 1)
    ]
    return [[signed[i + j] for j in range(order + 1)] for i in range(order + 1)], q[0]


def positive_direction(matrix):
    n = len(matrix)
    for i in range(n):
        if matrix[i][i] > 0:
            return [Fraction(int(i == j)) for j in range(n)]
    pivot = next((i for i in range(n) if matrix[i][i] < 0), None)
    if pivot is None:
        for i in range(n):
            for j in range(i):
                if matrix[i][j]:
                    return [
                        Fraction((matrix[i][j] > 0) * 2 - 1)
                        if k == i
                        else Fraction(k == j)
                        for k in range(n)
                    ]
        return None
    free = [i for i in range(n) if i != pivot]
    d = Fraction(matrix[pivot][pivot])
    reduced = [
        [matrix[i][j] - matrix[i][pivot] * matrix[pivot][j] / d for j in free]
        for i in free
    ]
    v = positive_direction(reduced)
    if v is None:
        return None
    result = [Fraction(0)] * n
    for i, value in zip(free, v):
        result[i] = value
    result[pivot] = -sum(matrix[pivot][i] * result[i] for i in free) / d
    return result


def form(matrix, direction):
    return sum(
        matrix[i][j] * u * v
        for i, u in enumerate(direction)
        for j, v in enumerate(direction)
    )


def main():
    n, prime, root, bound = 8, 113, 35, 5
    m, order = 41, 2
    left_grade, right_grade = 2, 3
    row = [(pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)]

    def sides(left_prefix, right_prefix):
        return (
            marginal(row, left_grade, m, 2 * order + 2, left_prefix),
            marginal(row, right_grade, m, 2 * order + 2, right_prefix),
        )

    def query(left, right, residue, target):
        return gram(
            left[residue],
            right[(residue - target) % m],
            left_grade,
            right_grade,
            target,
            m,
            bound,
            order,
        )

    left, right = sides((), ())
    explicit = query(left, right, 11, -prime)[0]
    assert explicit == [
        [-198, -712, -2684],
        [-712, -2684, -10420],
        [-2684, -10420, -41060],
    ]
    assert positive_direction([m[:2] for m in explicit[:2]]) is None
    assert form(explicit, [8, -6, 1]) == 92
    wins = []
    for carry in range(-(bound // 2), bound // 2 + 1):
        target = carry * prime
        for residue in range(m):
            matrix, count = query(left, right, residue, target)
            v = positive_direction(matrix)
            if v is not None:
                scale = lcm(*(x.denominator for x in v))
                v = [int(scale * x) for x in v]
                assert form(matrix, v) > 0
                wins.append((target, residue, count, v))
    assert wins and any(target == -prime and r == 11 for target, r, _, _ in wins)
    target, residue, pairs, direction = wins[0]
    initial_mass = form(query(left, right, residue, target)[0], direction)
    prefixes = [(), ()]
    calls = 0
    for side in (0, 1):
        for _ in row:
            grade = (left_grade, right_grade)[side]
            remaining = grade - sum(x * x for x in prefixes[side])
            for digit in range(-isqrt(remaining), isqrt(remaining) + 1):
                trial = prefixes.copy()
                trial[side] += (digit,)
                calls += 1
                if form(query(*sides(*trial), residue, target)[0], direction) > 0:
                    prefixes = trial
                    break
            else:
                raise AssertionError("positive descent has no positive child")

    d = tuple(x - y for x, y in zip(*prefixes))
    assert (
        sum(x * x for x in d) == bound and sum(x * y for x, y in zip(d, row)) == target
    )
    audited = []
    for word in brute_words(n, bound):
        if any(word) and sum(x * y for x, y in zip(word, row)) % prime == 0:
            audited.append(word)
    assert len(audited) == 32 and all(
        sum(x * x for x in word) == bound for word in audited
    )
    assert d in audited
    print(
        f"found {len(wins)} positive keys among {m * (1 + 2 * (bound // 2))} tested cells"
    )
    print(
        f"carry {target}, coarse key {residue}, pairs {pairs}, signed sum {initial_mass}"
    )
    print(f"{calls} conditional transfers recovered {d}, energy {bound}")
    print(
        "control key 11 has 7 pairs and constant sum -198; degree-two direction gives +92"
    )


if __name__ == "__main__":
    main()
