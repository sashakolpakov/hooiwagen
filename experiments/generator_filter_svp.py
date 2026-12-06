"""Exact replay of the dominant-coefficient SVP algorithm in Z[X]/(X^n+1).

Run with standard Python.  Both solvers return the squared minimum and
all integer preimages of shortest vectors, in the original generator chart.
The reference solver uses rational LDL sphere enumeration. A separate
finite-depth check verifies the centered recurrence for an interior trinomial.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm


def shift(word, exponent):
    """Multiply by X**exponent, including the signs at the ends."""
    n = len(word)
    result = [0] * n
    for i, value in enumerate(word):
        turns, j = divmod(i + exponent, n)
        result[j] = -value if turns % 2 else value
    return tuple(result)


def orbit(word):
    rotations = [shift(word, i) for i in range(len(word))]
    return set(rotations) | {tuple(-v for v in w) for w in rotations}


def primitive(generator):
    coeffs = tuple(map(Fraction, generator))
    n = len(coeffs)
    if n < 1 or n & (n - 1) or not any(coeffs):
        raise ValueError("expected a nonzero generator in power-of-two degree")
    denominator = lcm(*(c.denominator for c in coeffs))
    integers = tuple(int(c * denominator) for c in coeffs)
    content = gcd(*integers)
    return tuple(c // content for c in integers), Fraction(content, denominator)


def product(g, x):
    result = [0] * len(x)
    for j, c in enumerate(g):
        if c:
            for i, v in enumerate(shift(x, j)):
                result[i] += c * v
    return tuple(result)


def squared(word):
    return sum(c * c for c in word)


@cache
def short_output_representatives(n):
    """One representative per signed-rotation orbit of energy 1 through 8."""
    seen, representatives = set(), []

    def visit(prefix, remaining):
        if len(prefix) == n:
            if remaining < 8 and prefix not in seen:
                representatives.append(prefix)
                seen.update(orbit(prefix))
            return
        limit = isqrt(remaining)
        for c in range(-limit, limit + 1):
            visit(prefix + (c,), remaining - c * c)

    visit((), 8)
    return representatives


def invert_filter(y, factor):
    """Invert 1-U integrally or report failure. None denotes the identity."""
    if factor is None:
        return y
    exponent, sign = factor
    length = len(y) // gcd(len(y), exponent)
    # U**length = -1, so (1+U+...+U**(length-1))/2 is the inverse.
    power = y
    total = list(y)
    for _ in range(1, length):
        power = tuple(sign * v for v in shift(power, exponent))
        for i, v in enumerate(power):
            total[i] += v
    if any(c % 2 for c in total):
        return None
    return tuple(c // 2 for c in total)


def dominant_minimum(generator):
    g, scale = primitive(generator)
    n = len(g)
    j = max(range(n), key=lambda i: abs(g[i]))
    normalized = shift(g, -j)
    if normalized[0] < 0:
        normalized = tuple(-v for v in normalized)
    deficit = normalized[0] - sum(map(abs, normalized[1:]))
    if deficit < 0:
        raise ValueError("a coefficient must dominate the sum of the others")
    factors = [(i, -1 if c > 0 else 1)
               for i, c in enumerate(normalized) if i and c]
    if deficit:
        factors.append(None)

    best = squared(g)
    shell = set()
    outputs = short_output_representatives(n)
    for first, second in combinations_with_replacement(factors, 2):
        for y in outputs:
            z = invert_filter(y, first)
            if z is None:
                continue
            x = invert_filter(z, second)
            if x is None:
                continue
            cost = squared(product(g, x))
            if cost < best:
                best, shell = cost, set()
            if cost == best:
                shell.update(orbit(x))
    assert shell
    return best * scale * scale, shell


def sphere_minimum(generator):
    """Independent sphere search with exact LDL and a moving rational bound."""
    g, scale = primitive(generator)
    n = len(g)
    columns = [shift(g, i) for i in range(n)]
    gram = [[sum(u * v for u, v in zip(a, b)) for b in columns]
            for a in columns]
    lower = [[Fraction(i == j) for j in range(n)] for i in range(n)]
    diagonal = []
    for j in range(n):
        pivot = gram[j][j] - sum(lower[j][k] ** 2 * diagonal[k]
                                 for k in range(j))
        diagonal.append(Fraction(pivot))
        assert pivot > 0
        for i in range(j + 1, n):
            correction = sum(lower[i][k] * lower[j][k] * diagonal[k]
                             for k in range(j))
            lower[i][j] = (gram[i][j] - correction) / diagonal[j]

    best = Fraction(gram[0][0])
    shell = set()
    x = [0] * n

    def visit(i, spent):
        nonlocal best, shell
        if spent > best:
            return
        if i < 0:
            if any(x):
                if spent < best:
                    best, shell = spent, set()
                shell.add(tuple(x))
            return
        center = -sum((lower[j][i] * x[j] for j in range(i + 1, n)),
                      Fraction())
        num, den = center.numerator, center.denominator
        radius_squared = (best - spent) / diagonal[i]
        step = isqrt(radius_squared.numerator * den * den
                     // radius_squared.denominator)
        low = -((step - num) // den)
        high = (num + step) // den
        for v in range(low, high + 1):
            x[i] = v
            visit(i - 1, spent + diagonal[i] * (v - center) ** 2)

    visit(n - 1, Fraction())
    assert shell and all(squared(product(g, x)) == best for x in shell)
    return best * scale * scale, shell


def check_centered_recurrence():
    """Check all 64 paths at depth six, independently of the theorem's depth."""
    g = (3, 2, 2, 0, 0, 0, 0, 0)
    s = Fraction(-3, 2)
    assert s == Fraction(g[2] ** 2 - g[0] ** 2 - g[1] ** 2, g[0] * g[1])
    witness = (1, 0, -1, 1, 0, -1, 1, 0)
    word = product(g, witness)
    cost, shell = sphere_minimum(g)
    assert witness in shell and squared(word) == cost == 9

    depth = 6
    mass = Fraction()
    mean_square = Fraction()
    moments = [[Fraction() for _ in range(depth)] for _ in range(depth)]
    leaves = 0
    half = Fraction(1, 2)

    def visit(states, digits, probability):
        nonlocal mass, mean_square, leaves
        last = states[-1] if states else Fraction()
        previous = states[-2] if len(states) >= 2 else Fraction()
        if len(states) < depth:
            predictor = s * last - previous
            r = (predictor + half) % 1 - half
            children = [(r + 1, (1 - r) / 2), (r - 1, (1 + r) / 2)]
            assert sum(q * p for q, p in children) == 0
            assert sum(q * q * p for q, p in children) == 1 - r * r
            for q, p in children:
                digit = q - predictor
                assert digit.denominator == 1 and abs(q) <= 3 * half
                visit(states + (q,), digits + (int(digit),), probability * p)
            return

        # Multiply formal polynomials before any reduction modulo X^n+1.
        lhs = [Fraction() for _ in range(depth + 2)]
        for j, q in enumerate(states):
            lhs[j] += q
            lhs[j + 1] -= s * q
            lhs[j + 2] += q
        assert tuple(lhs) == digits + (previous - s * last, last)

        leaves += 1
        mass += probability
        mean_square += probability * squared(product(states, word))
        for i in range(depth):
            for j in range(depth):
                moments[i][j] += probability * states[i] * states[j]

    visit((), (), Fraction(1))
    assert leaves == 2**depth and mass == 1
    assert all(moments[i][j] == 0 for i in range(depth) for j in range(i))
    variance_sum = sum(moments[i][i] for i in range(depth))
    assert mean_square == variance_sum * squared(word) <= depth * cost
    print(f"centered recurrence: depth {depth}, {leaves} exact paths, "
          f"SVP squared minimum {cost}, E[||Q(X)gx||²] = "
          f"{variance_sum} × {cost} = {mean_square}")


def main():
    fixtures = {
        "monomial": (0, Fraction(-3, 5)),
        "balanced binomial": (1, 0, 1, 0),
        "three-term boundary": (2, -1, 0, 1),
        "rotated rational boundary": (Fraction(3, 11), 0, Fraction(-3, 11),
                                      Fraction(-6, 11)),
        "four-term boundary": (3, 0, 0, -1, 0, 0, -1, -1),
        "full-support strict": (1, -2, 1, 3, -2, 19, 2, -1),
        "full-support boundary": (8, -1, 1, -1, 2, 1, -1, -1),
        "large coefficients": (2**100 + 17, 0, -(2**100), 0, 0, 9, 0, -8),
    }
    for name, g in fixtures.items():
        result = dominant_minimum(g)
        assert result == sphere_minimum(g), name
        cost, shell = result
        if name in ("three-term boundary", "four-term boundary"):
            assert cost < squared(g) and all(squared(x) > 1 for x in shell)
        print(f"{name}: n={len(g)}, squared minimum {cost}, "
              f"{len(shell)} shortest vectors, "
              f"preimage support {min(sum(c != 0 for c in x) for x in shell)}"
              f"..{max(sum(c != 0 for c in x) for x in shell)}")
    check_centered_recurrence()


if __name__ == "__main__":
    main()
