"""Exact fourth-moment promotion on input-only rounded native charts."""

from itertools import product
from math import isqrt, lcm

from sympy import Matrix


def energy(word):
    return sum(v * v for v in word)


def entries_through(n, cap):
    if not n:
        yield ()
        return
    for digit in range(-isqrt(cap), isqrt(cap) + 1):
        for tail in entries_through(n - 1, cap - digit * digit):
            yield (digit,) + tail


def coefficient(word, index):
    wrap, position = divmod(index, len(word))
    return (-1 if wrap % 2 else 1) * word[position]


def translate(word, shift, sign):
    return tuple(sign * coefficient(word, i + shift) for i in range(len(word)))


def orbit(word):
    return {translate(word, i, s) for i in range(len(word)) for s in (-1, 1)}


def cent(value, p):
    return (value + p // 2) % p - p // 2


def cubic_reading(word, lag, sign):
    """Linear combinations of signed fourth moments on the fixed grade."""
    n = len(word)
    grade = energy(word)
    sensor = tuple(word[j] + sign * coefficient(word, j + lag) for j in range(n))
    # The degree-two pieces are trace contractions of the fourth moment;
    # use the known grade and compute the same integer with one orbit scan.
    excess = sum(value**4 for value in sensor) - energy(sensor)
    if excess != 12:
        return None
    first = [
        sum(sensor[j]**3 * coefficient(word, j + d) for j in range(n)) for d in range(n)
    ]
    second = [
        sum(sensor[j] * coefficient(word, j + d) for j in range(n)) for d in range(n)
    ]
    result = tuple((x - y) // 6 for x, y in zip(first, second))
    assert all(x - y == 6 * v for x, y, v in zip(first, second, result))
    assert energy(result) == grade
    return result


def lag_deficit_reading(word, lag):
    """The difference of two positive fourth-order orbit coefficients."""
    shifted = tuple(coefficient(word, j + lag) for j in range(len(word)))
    square_difference = tuple(a * a - b * b for a, b in zip(word, shifted))
    deficit = sum(x * x for x in square_difference) // 2
    if deficit != 1:
        return None
    result = tuple(
        sum(word[j] * square_difference[j] * coefficient(word, j + d)
            for j in range(len(word)))
        for d in range(len(word))
    )
    assert energy(result) == energy(word)
    return result


def observe(gram, lo, hi, word):
    for i, value in enumerate(word):
        lo[i] = min(lo[i], value)
        hi[i] = max(hi[i], value)
    augmented = (1,) + word
    for i, u in enumerate(augmented):
        for j, v in enumerate(augmented):
            gram[i][j] += u * v


def affine_readout(gram, lo, hi, h, p, grade, dimension_cap):
    """Reconstruct the actual affine hull from its Gram and use one p-check."""
    n = len(lo)
    extended = Matrix(gram)
    _, pivots = extended.rref()
    assert pivots[0] == 0
    cap = len(pivots) - 1
    if cap > dimension_cap:
        return cap, 0, []
    kernel_coordinates = extended.extract(pivots, pivots)
    # Columns express 1 and all actual word coordinates in a physical pivot basis.
    expansion = kernel_coordinates.inv() * extended.extract(pivots, range(n + 1))
    denominators = lcm(*(int(part.q) for part in expansion))
    check = [sum(int(denominators * expansion[i, j + 1]) * h[j] for j in range(n)) % p
             for i in range(cap + 1)]
    checksum_pivot = next((i for i in range(1, cap + 1) if check[i]), None)
    if checksum_pivot is None and check[0]:
        return cap, 0, []
    payable_coordinates = [i for i in range(1, cap + 1) if i != checksum_pivot]
    menus = [range(lo[pivots[i] - 1], hi[pivots[i] - 1] + 1) for i in payable_coordinates]
    trials = 0
    found = []
    for choices in product(*menus):
        trials += 1
        coefficients = [1] + [0] * cap
        for i, value in zip(payable_coordinates, choices):
            coefficients[i] = value
        if checksum_pivot is not None:
            finite_value = -sum(check[i] * coefficients[i] for i in range(cap + 1))
            finite_value *= pow(check[checksum_pivot], -1, p)
            coefficients[checksum_pivot] = cent(finite_value, p)
        actual = Matrix(1, cap + 1, coefficients) * expansion
        if any(value.q != 1 for value in actual):
            continue
        word = tuple(map(int, actual[1:]))
        if any(not lo[i] <= val <= hi[i] for i, val in enumerate(word)):
            continue
        if energy(word) == grade and sum(v * a for v, a in zip(word, h)) % p == 0:
            found.append(word)
    return cap, trials, found


def replay(n, p, omega, grade, use_lag_deficit=False):
    h = [cent(pow(omega, j, p), p) for j in range(n)]
    aux_modulus, rounding = 29, 13
    rounded = [(2 * rounding * t + p) // (2 * p) for t in h]
    written_rows = [(0, 0)] + [(d, s) for d in range(1, n // 2 + 1) for s in (-1, 1)]
    if use_lag_deficit:
        written_rows = [(d, 0) for d in range(1, n // 2 + 1)]
    def coarse_carries(word):
        score = sum(t * d for t, d in zip(rounded, word))
        # Only this auxiliary residue of the raw evaluator is used before the cut.
        auxiliary = sum((t % aux_modulus) * d for t, d in zip(h, word)) % aux_modulus
        return [
            b for b in range(-(grade // 2), grade // 2 + 1)
            if abs(score - rounding * b) <= grade // 2 and (auxiliary - p * b) % aux_modulus == 0
        ]

    grams = {}
    grade_records = 0
    marked_updates = 0
    for word in entries_through(n, grade):
        if energy(word) != grade:
            continue
        grade_records += 1
        carries = [] if use_lag_deficit else coarse_carries(word)
        if not use_lag_deficit and not carries:
            continue
        for lag, sign in written_rows:
            value = (
                lag_deficit_reading(word, lag) if use_lag_deficit
                else cubic_reading(word, lag, sign)
            )
            if value is None:
                continue
            local_carries = coarse_carries(value) if use_lag_deficit else carries
            for carry in local_carries:
                key = (lag, sign, carry)
                if key not in grams:
                    grams[key] = ([[0] * (n + 1) for _ in range(n + 1)],
                                  [isqrt(grade)] * n, [-isqrt(grade)] * n)
                observe(*grams[key], value)
                marked_updates += 1
    tested = {}
    arithmetic_trials = 0
    acquired = set()
    zero_rank = 0
    for key, (gram, lo, hi) in sorted(grams.items()):
        dimension, trials, words = affine_readout(gram, lo, hi, h, p, grade, dimension_cap=2)
        arithmetic_trials += trials
        if dimension <= 2:
            zero_rank += dimension == 0
            tested[key] = dimension, sum(a != b for a, b in zip(lo, hi)), words
        for word in words:
            acquired.update(orbit(word))
    assert acquired
    # Independent exact audit uses the full original p only here.
    reference = [
        w for w in entries_through(n, grade)
        if any(w) and sum(t * d for t, d in zip(h, w)) % p == 0
    ]
    assert min(map(energy, reference)) == grade
    assert set(reference) == acquired
    if use_lag_deficit:
        assert all(
            cubic_reading(word, lag, sign) is None
            for word in reference
            for lag in range(1, n)
            for sign in (-1, 1)
        )
    success = [(key, d, width, len(words)) for key, (d, width, words) in tested.items() if words]
    print(f"n={n} p={p} grade={grade} grade_records={grade_records} mark_updates={marked_updates} "
          f"branches={len(grams)} paid_rank_at_most_2={len(tested)} ranked_zero={zero_rank} "
          f"post_gram_native_trials={arithmetic_trials} decoded={len(acquired)}")
    print(f"nonempty_affine_branches={success}")


if __name__ == "__main__":
    replay(8, 337, 191, 6)
    replay(8, 113, 35, 5)
    replay(8, 881, 767, 7, use_lag_deficit=True)
