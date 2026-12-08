"""Check the actual rational one-place Gram against independent source balls.

Run with python3 -B experiments/one_hot_fourier_place.py. Python-flint supplies
rigorous enclosures only for the independent frequency check.
"""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from flint import arb, ctx

from exact_grade_one_check import ambient_size, binomial_plane, gaussian_plane, norm, rotate
from native_periodic_cost import integer_ball


def mul(u, v):
    n = len(u)
    product = [0] * n
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            k = i + j
            product[k % n] += a * b if k < n else -a * b
    return tuple(product)


def power(u, exponent):
    result = (1,) + (0,) * (len(u) - 1)
    while exponent:
        if exponent % 2:
            result = mul(result, u)
        u = mul(u, u)
        exponent //= 2
    return result


def duplicate_and_rotate_source(n, bound):
    for x in integer_ball(n, bound // 3):
        yield 3 * norm(x), x + x + rotate(x)


def golay_pair(n):
    p = q = (1,)
    while len(p) < n:
        p, q = p + q, p + tuple(-x for x in q)
    return p, q


def checkerboard_source(p, q, bound):
    n = len(p)
    assert bound == n
    yield 0, (0,) * (2 * n)
    units = [tuple(int(j == i) for j in range(n)) for i in range(n)]
    for i, j in combinations(range(n), 2):
        for s, t in product((-1, 1), repeat=2):
            v = tuple(s*a + t*b for a,b in zip(units[i], units[j]))
            twice_word = mul(q, v) + tuple(-x for x in mul(p, v))
            assert all(x in (-2, 0, 2) for x in twice_word)
            word = tuple(x // 2 for x in twice_word)
            assert sum(x != 0 for x in word) == n
            yield n, word


def run(n, source_cap, scale, rows, source, precision):
    cap = source_cap * scale
    ceil_root = isqrt(cap - 1) + 1
    bound = max(sum(sum(map(abs, a)) for a in row) for row in rows)
    radix = 2 * max(1, ceil_root * bound) + 1
    weights = []
    for lane in zip(*rows):
        weights.append(tuple(sum(radix**j * (a[i] if i < len(a) else 0)
                                 for j, a in enumerate(lane)) for i in range(n)))
    height = sum(sum(map(abs, a)) for a in weights)
    upper = max(1, n * ceil_root * height)
    target = n * (cap + 1) * upper**(n - 2)
    if n == 2:
        num, den, exponent = (target, 0), 1, 0
    else:
        d = (max(target, 2**precision * height**2) - 1).bit_length()
        exponent = n * n * d
        factor = Fraction(n*n, 4*n*n - 16)
        base = tuple(factor.numerator * a for a in ((2, 1) + (0,)*(n-3) + (-1,)))
        num, den = power(base, exponent), factor.denominator**exponent
        for j in range(n // 2):
            angle = arb.pi() * (2*j + 1) / n
            t = (2 + 2 * angle.cos()) * factor.numerator / factor.denominator
            value = t**exponent
            if j == 0:
                assert value > target
            else:
                assert value > 0 and value * height**2 < arb(1) / 2**precision

    # Columns of y -> ay. Compute the full scaled Gram through coefficient
    # dot products, independent of plane-membership and residual-zero checks.
    columns = []
    for a in weights:
        for _ in range(n):
            columns.append(a)
            a = rotate(a)
    weighted = [mul(num, col) for col in columns]
    dim = len(columns)
    gram = [[sum(a*b for a,b in zip(columns[i], weighted[j])) + (den if i == j else 0)
             for j in range(dim)] for i in range(dim)]
    assert all(gram[i][j] == gram[j][i] for i in range(dim) for j in range(i))
    expected = {word: grade * scale for grade, word in source(source_cap)}
    actual = {}
    count = 0
    for word in integer_ball(dim, cap):
        count += 1
        nz = [(i, x) for i, x in enumerate(word) if x]
        energy = sum(gram[i][j]*x*y for i,x in nz for j,y in nz)
        if energy <= cap * den:
            assert energy % den == 0
            actual[word] = energy // den
    assert count == ambient_size(dim, cap) and expected == actual
    least = min(grade for grade in actual.values() if grade)
    ties = sum(grade == least for grade in actual.values())
    print(f"degree {n}, {len(rows)} rows, {count} ambient, {len(actual)} retained, "
          f"first grade {least} ({ties} ties), denominator {den.bit_length()} bits, "
          f"weight exponent {exponent}")


if __name__ == "__main__":
    ctx.prec = 180
    run(2, 2, 8, [((1,), (-1,-1), (0,)), ((-1,), (-1,), (1,))], gaussian_plane, 16)
    run(4, 10, 1, [((-2,1), (1,))], binomial_plane, 32)
    run(8, 4, 1, [((1,),(-1,),(0,)), ((0,1),(0,),(-1,))],
        lambda bound: duplicate_and_rotate_source(8,bound), 40)
    p, q = golay_pair(4)
    run(4, 4, 1, [(p, q)], lambda bound: checkerboard_source(p, q, bound), 24)
