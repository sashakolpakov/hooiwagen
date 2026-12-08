"""Frozen exact checks. Requires Python 3.8 or later."""

from itertools import combinations, product
import json
from pathlib import Path
import random


def unit(n, i, value=1):
    word = [0] * n
    word[i] = value
    return word


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def multiply(a, b):
    n = len(a)
    result = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j < n:
                    result[i + j] += x * y
                else:
                    result[i + j - n] -= x * y
    return result


def bits(a):
    return sum((x & 1) << i for i, x in enumerate(a))


def binary_rank(columns):
    pivots = {}
    for column in columns:
        word = bits(column)
        while word:
            index = word.bit_length() - 1
            if index not in pivots:
                pivots[index] = word
                break
            word ^= pivots[index]
    return len(pivots)


def nonzero_ball_four(n):
    for weight in range(1, 5):
        for support in combinations(range(n), weight):
            for signs in product((-1, 1), repeat=weight):
                word = [0] * n
                for i, sign in zip(support, signs):
                    word[i] = sign
                yield word
    for i in range(n):
        for value in (-2, 2):
            yield unit(n, i, value)


def centered_energy(a, h, modulus):
    def cost(b):
        return sum(((x + modulus // 2) % modulus - modulus // 2) ** 2 for x in b)
    return cost(a) + cost(multiply(h, a))


def graph_columns(h, modulus):
    n = len(h)
    basis = [unit(n, i) for i in range(n)]
    return ([x + multiply(h, x) for x in basis]
            + [[0] * n + unit(n, i, modulus) for i in range(n)])


def run(n, b, modulus):
    period = 2 * modulus
    common_norm = 1 + b * b
    assert modulus > 8 * common_norm
    one = unit(n, 0)
    skew = add(unit(n, 1), unit(n, n - 1))  # X^(-1) = -X^(n-1).
    c = add(one, unit(n, n // 2, b))
    d = add(one, unit(n, n // 2, -b))
    assert multiply(c, d) == unit(n, 0, common_norm)
    ratio = [x * pow(common_norm, -1, period) % period for x in multiply(c, c)]
    h = [x % period for x in multiply(ratio, add(one, [k * (modulus // 2) for k in skew]))]
    assert bits(h) == 1

    baseline = graph_columns(one, modulus)
    candidate = graph_columns(h, modulus)
    for i in range(2 * n):
        for j in range(2 * n):
            assert (dot(baseline[i], baseline[j]) - dot(candidate[i], candidate[j])) % period == 0

    rng = random.Random(20261207 + n + modulus + b)
    inputs = [[0] * n, [modulus // 2] * n, [modulus // 2 - 1] * n,
              [modulus // 2 - (i % 2) for i in range(n)]]
    inputs += [unit(n, i, sign) for i in range(n) for sign in (-1, 1)]
    inputs += [[rng.randrange(modulus) for _ in range(n)] for _ in range(64)]
    for a in inputs:
        assert (centered_energy(a, h, modulus) - centered_energy(a, one, modulus)) % period == 0

    columns = [multiply(skew, unit(n, i)) for i in range(n)]
    assert binary_rank(columns) == n - 2
    kernel = set()
    for s, t in product(range(2), repeat=2):
        w = [s, t] * (n // 2)
        assert bits(multiply(skew, w)) == 0
        kernel.add(bits(w))
    assert len(kernel) == 4

    minimum = 8 * common_norm
    tested, ties, even_ties = 0, 0, 0
    for w in nonzero_ball_four(n):
        tested += 1
        if bits(w) not in kernel:
            continue
        x, y = multiply(d, w), multiply(c, w)
        assert all((u - v) % modulus == 0 for u, v in zip(y, multiply(h, x)))
        assert dot(x, x) + dot(y, y) == minimum
        ties += 1
        even_ties += bits(x) == 0
    assert even_ties == 2 * n
    assert ties == (48 if n == 8 else 2 * n)
    return {"n": n, "Q": modulus, "b": b, "gram_entries_checked": (2 * n) ** 2,
            "physical_inputs_checked": len(inputs), "binary_skew_kernel_dimension": 2,
            "guarded_ball_words_tested": tested, "baseline_minimum": 2,
            "baseline_even_input_ties": 0, "minimum": minimum,
            "minimum_ties": ties, "even_input_ties": even_ties}


if __name__ == "__main__":
    cases = [(n, 0, q) for n in (8, 16) for q in (16, 32)]
    cases += [(16, 2, 64), (16, 4, 256)]
    records = [run(*case) for case in cases]
    Path(__file__).with_name("results.json").write_text(json.dumps(records, indent=2) + "\n")
    print(json.dumps(records))
