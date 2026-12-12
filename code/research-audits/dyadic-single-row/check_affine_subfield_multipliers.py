"""Exact half-shift replay for the subfield Q(zeta_8) in Q(zeta_16)."""

from collections import Counter
from itertools import product


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def sqrt_two(x):
    """Multiplication by zeta_16^2 + zeta_16^(-2) in the power basis."""
    return add(tuple(-a for a in x[-2:]) + x[:-2],
               x[2:] + tuple(-a for a in x[:2]))


def tilt_cost(x):
    return 2 * dot(x, x) + dot(x, sqrt_two(x))


def scalar_unit_power(exponent):
    """Return (a,b) with a+b sqrt(2)=(1+sqrt(2))^exponent."""
    a, b = 1, 0
    step = 1 if exponent >= 0 else -1
    for _ in range(abs(exponent)):
        a, b = step * a + 2 * b, a + step * b
    return a, b


def multiply(coefficients, x):
    a, b = coefficients
    return add(scale(a, x), scale(b, sqrt_two(x)))


def tilted_list(cap):
    # The two parity blocks of four coordinates are orthogonal. The
    # eigenvalue 2-sqrt(2)>1/2 bounds each coefficient by sqrt(2 cap).
    from math import isqrt

    bound = isqrt(2 * cap)
    block = []
    for v in product(range(-bound, bound + 1), repeat=4):
        even = tuple(z for a in v for z in (a, 0))
        grade = tilt_cost(even)
        if grade <= cap:
            block.append((grade, v))
    return {tuple(z for pair in zip(u, v) for z in pair)
            for gu, u in block for gv, v in block if gu + gv <= cap}


def direct_half_grid():
    # Store 2x. Integer words through squared norm 4 have entries up to 2.
    def extend(prefix, budget):
        if len(prefix) == 8:
            yield tuple(prefix)
            return
        for a in range(-2, 3):
            if a * a <= budget:
                yield from extend(prefix + [a], budget - a * a)
    return set(extend([], 4))


def main():
    zero = (0,) * 8
    base = tilted_list(8)
    graded = direct_half_grid()
    counts = Counter(sum(a * a for a in v) for v in graded)
    assert counts == {0: 1, 1: 16, 2: 112, 3: 448, 4: 1136}
    offsets = {tuple(a % 2 for a in v) for v in graded}
    assert len(offsets) == 163

    for j in (0, 20):
        forward = scalar_unit_power(j)
        backward = scalar_unit_power(-j)
        # q_(tau_j)(y) = q_(tau_0)((1+sqrt(2))^j y), a bijection
        # of the complete homogeneous lists preserving exact grades.
        homogeneous = {multiply(backward, y) for y in base}
        recovered = set()
        for y in homogeneous:
            z = multiply(forward, y)
            assert z in base and tilt_cost(z) <= 8
            # For v=2x, the two divisions give v=z and v=(1+sqrt(2))z.
            for v in (z, add(z, sqrt_two(z))):
                if dot(v, v) <= 4:
                    recovered.add(v)
        assert recovered == graded
        assert zero in recovered
        print(f"j={j}, tilted list={len(homogeneous)}, "
              f"nonzero recovered={len(recovered)-1}, occupied half-shifts={len(offsets)}")


if __name__ == "__main__":
    main()
