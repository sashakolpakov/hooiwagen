"""Acquire a signed joint histogram and price its strict dyadic levels."""

from functools import cache
from itertools import pairwise
from math import comb
from random import Random

from flint import fmpq_mat, fmpq_poly, fmpz, fmpz_mat


def raw_moments(choices, order):
    moments = [1] + [0] * order
    for row in choices:
        totals = [sum(v**j for v in row) for j in range(order + 1)]
        moments = [
            sum(comb(j, i) * moments[i] * totals[j - i] for i in range(j + 1))
            for j in range(order + 1)
        ]
    return moments


def signed_moments(raw, step):
    powers = [step**j for j in range(len(raw))]
    return [
        raw[j] - sum(comb(j, i) * raw[i] * powers[j - i] for i in range(j + 1))
        for j in range(len(raw))
    ]


def interpolate_integer_grid(values):
    result = fmpq_poly()
    basis = fmpq_poly([1])
    for i in range(len(values)):
        result += values[0] * basis
        values = [b - a for a, b in pairwise(values)]
        basis = basis * fmpq_poly([-i, 1]) / (i + 1)
    return result


def step_polynomial(raw, limit):
    """Interpolate the signed, linearly corrected Hankel determinant."""
    values = []
    for t in range((limit + 1) ** 2 + 1):
        m = signed_moments(raw, t)
        gram = [
            [t * m[i + j] - 2 * m[i + j + 1] for j in range(limit + 1)]
            for i in range(limit + 1)
        ]
        values.append(fmpz_mat(gram).det())
    return interpolate_integer_grid(values)


def fit_numerator(moments, limit):
    gram = fmpq_mat([[moments[i + j] for j in range(limit)] for i in range(limit)])
    rank = gram.rank()
    if not rank:
        return [] if not any(moments) else None
    square = fmpq_mat([[moments[i + j] for j in range(rank)] for i in range(rank)])
    if square.rank() != rank:
        return None
    coefficients = square.solve(fmpq_mat([[-moments[i + rank]] for i in range(rank)]))
    relation = fmpq_poly([coefficients[j, 0] for j in range(rank)] + [1])
    roots = relation.roots()
    if len(roots) != rank or any(root.denominator != 1 for root, _ in roots):
        return None
    nodes = [int(root) for root, _ in roots]
    matrix = fmpq_mat([[x**j for x in nodes] for j in range(rank)])
    weights = matrix.solve(fmpq_mat([[moments[j]] for j in range(rank)]))
    if any(weights[i, 0].denominator != 1 for i in range(rank)):
        return None
    atoms = [(x, int(weights[i, 0])) for i, x in enumerate(nodes)]
    if any(sum(c * x**j for x, c in atoms) != m for j, m in enumerate(moments)):
        return None
    return atoms


def decode(z, base, lower, upper):
    a = lower + (z - lower) % base
    b = (z - a) // base
    return (a, b) if a <= upper and lower <= b <= upper else None


@cache
def evaluate_row(row, at, modulus):
    return sum(pow(at, z, modulus) for z in row) % modulus


def check_histogram(choices, step, atoms, modulus, points):
    for at in points:
        product = 1
        for row in choices:
            product = product * evaluate_row(row, at, modulus) % modulus
        expected = (1 - pow(at, step, modulus)) * product % modulus
        actual = sum(c * pow(at, a, modulus) for a, c in atoms) % modulus
        if expected != actual:
            return False
    return True


def ray_model(choices, h, limit, modulus, points, step=None):
    base = 4 * h + 1
    raw = raw_moments(choices, 2 * limit + 1)
    if step is None:
        locator = step_polynomial(raw, limit)
        assert locator
        candidates = sorted(
            {
                int(root)
                for root, _ in locator.roots()
                if root.denominator == 1 and root > 0
            }
        )
    else:
        candidates = [step]
    for candidate in candidates:
        direction = decode(candidate, base, -h, h)
        if direction is None:
            continue
        atoms = fit_numerator(signed_moments(raw, candidate), limit)
        if atoms is None:
            continue
        decoded = [decode(z, base, -h, 2 * h) for z, _ in atoms]
        if any(pair is None for pair in decoded):
            continue
        if not check_histogram(choices, candidate, atoms, modulus, points):
            continue
        rays = [(a, b, c) for (a, b), (_, c) in zip(decoded, atoms)]
        return candidate, direction, rays
    raise AssertionError("the prescribed chart should have a verified model")


def ceil_div(a, b):
    return -(-a // b)


def ray_indices(origin, increment, lo, hi):
    if increment < 0:
        return ray_indices(-origin, -increment, -hi, -lo)
    assert increment > 0
    return max(0, ceil_div(lo - origin, increment)), (hi - origin) // increment


def interval_totals(model, total, lo, hi, prime=None):
    """Count and sum the first two raw-score moments over an A interval."""
    _, (inc_a, inc_b), rays = model
    assert inc_a + inc_b == 0
    result = [0, 0, 0]
    for a, b, coefficient in rays:
        assert a + b == total
        start, end = ray_indices(a, inc_a, max(0, lo), min(total, hi))
        stride = 1
        if prime is not None:
            residue = (total - 2 * a) * pow(2 * inc_a, -1, prime) % prime
            start += (residue - start) % prime
            stride = prime
        if end < start:
            continue
        count = 1 + (end - start) // stride
        first = 2 * (a + start * inc_a) - total
        delta = 2 * inc_a * stride
        s1 = count * (count - 1) // 2
        s2 = count * (count - 1) * (2 * count - 1) // 6
        row = [
            count,
            count * first + delta * s1,
            count * first**2 + 2 * first * delta * s1 + delta**2 * s2,
        ]
        for i, value in enumerate(row):
            result[i] += coefficient * value
    return result


def strict_window(total, bit, orientation):
    """Read the lone possible shared prefix on the line A+B=total."""
    scale = 1 << bit
    period = 2 * scale
    h = (total - scale) // (2 * period)
    if h < 0 or total - 2 * period * h > 3 * scale - 2:
        return 1, 0
    origin = period * h
    lo = max(origin + scale, total - origin - scale + 1)
    hi = min(origin + period - 1, total - origin)
    return (lo, hi) if orientation > 0 else (total - hi, total - lo)


@cache
def power_sum_polynomial(order, inclusive=False):
    """Return the power sum on [0,x), or [0,x] when inclusive."""
    values = [sum(i**order for i in range(x + inclusive)) for x in range(order + 2)]
    return interpolate_integer_grid(values)


def floor_moments(length, slope, intercept, modulus, order):
    indices = [(r, s) for r in range(order + 1) for s in range(order + 1 - r)]
    if not length:
        return dict.fromkeys(indices, 0)
    q_slope, slope = divmod(slope, modulus)
    q_intercept, intercept = divmod(intercept, modulus)
    top = (slope * (length - 1) + intercept) // modulus
    horizontal = [int(power_sum_polynomial(r)(length)) for r in range(order + 1)]
    if not top:
        table = {(r, s): 0 if s else horizontal[r] for r, s in indices}
    else:
        child = floor_moments(top, modulus, modulus - intercept - 1, slope, order)
        table = {(r, 0): horizontal[r] for r in range(order + 1)}
        for r, s in indices:
            if not s:
                continue
            coefficients = power_sum_polynomial(r, inclusive=True).coeffs()
            correction = sum(
                comb(s, j) * coefficient * child[j, k]
                for j in range(s)
                for k, coefficient in enumerate(coefficients)
            )
            assert correction.denominator == 1
            table[r, s] = horizontal[r] * top**s - int(correction)
    if not (q_slope or q_intercept):
        return table
    return {
        (r, s): sum(
            comb(s, i)
            * comb(s - i, j)
            * q_slope**i
            * q_intercept**j
            * table[r + i, s - i - j]
            for i in range(s + 1)
            for j in range(s - i + 1)
        )
        for r, s in indices
    }


def arbitrary_ray_window(a, b, u, v, length, bit):
    """Count one ray's positive orientation and its recentered first moments."""
    scale = 1 << bit
    modulus = 2 * scale
    lower = [(0, 0), (u, a - modulus + 1), (v, b - scale + 1)]
    upper = [(u, a - scale), (v, b)]
    forms = lower + upper
    cuts = {0, length}
    for i, (s, c) in enumerate(forms):
        for t, d in forms[i + 1 :]:
            if s != t:
                threshold = (d - c) // (s - t)
                cuts.update(k for k in (threshold, threshold + 1) if 0 < k < length)
    count = sum_left = sum_right = 0
    cuts = sorted(cuts)
    for lo, hi in pairwise(cuts):
        low_m, low_b = max(lower, key=lambda line: line[0] * lo + line[1])
        high_m, high_b = min(upper, key=lambda line: line[0] * lo + line[1])
        low_value, high_value = low_m * lo + low_b, high_m * lo + high_b
        if low_value > high_value:
            continue
        low = floor_moments(hi - lo, low_m, low_value - 1, modulus, 2)
        high = floor_moments(hi - lo, high_m, high_value, modulus, 2)
        local_count = high[0, 1] - low[0, 1]
        local_index_sum = high[1, 1] - low[1, 1] + lo * local_count
        local_h_sum = (high[0, 2] - low[0, 2] + local_count) // 2
        count += local_count
        sum_left += (
            (a - scale) * local_count + u * local_index_sum - modulus * local_h_sum
        )
        sum_right += (
            (scale - b) * local_count - v * local_index_sum + modulus * local_h_sum
        )
    return count, sum_left, sum_right


def audit_weighted_floor(rng):
    for _ in range(80):
        length = rng.randrange(30)
        slope, intercept = rng.randrange(-50, 51), rng.randrange(-50, 51)
        modulus = rng.randrange(1, 30)
        table = floor_moments(length, slope, intercept, modulus, 5)
        assert all(
            value
            == sum(
                i**r * ((slope * i + intercept) // modulus) ** s for i in range(length)
            )
            for (r, s), value in table.items()
        )
        a, b, u, v = (rng.randrange(15) for _ in range(4))
        bit = rng.randrange(6)
        direct = [0, 0, 0]
        for i in range(length):
            av, bv = a + u * i, b + v * i
            if av > bv and (av ^ bv).bit_length() == bit + 1:
                scale = 1 << bit
                split = (av // (2 * scale)) * 2 * scale + scale
                direct[0] += 1
                direct[1] += av - split
                direct[2] += split - bv
        assert arbitrary_ray_window(a, b, u, v, length, bit) == tuple(direct)

    length, bit = 1 << 128, 19
    scale = 1 << bit
    h_count = length // (2 * scale)
    assert arbitrary_ray_window(scale, 0, 1, 1, length, bit) == (
        h_count * scale,
        h_count * scale * (scale - 1) // 2,
        h_count * scale * (scale + 1) // 2,
    )
    print(f"one weighted strict level prices {h_count} attained shared prefixes")


def main():
    n = 128
    p = 59_649_589_127_497_217
    omega = 2
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    scale = (1 << n) - 1
    magnitudes = [2] + [1] * (n - 1)
    weights = [scale * (1 << i) * digit for i, digit in enumerate(magnitudes)]
    total = sum(weights)
    base = 4 * total + 1
    choices = [(weight, base * weight) for weight in weights]
    modulus = (1 << 607) - 1
    assert fmpz(modulus).is_prime()
    assert modulus > 8 * (total + 1) * (base + 1)
    rng = Random(18298)
    # Three common evaluations suffice even for simultaneous testing of all
    # high-to-low prefix domains in this fixture.
    points = tuple(rng.randrange(1, modulus) for _ in range(3))
    audit_weighted_floor(rng)
    limit = 4
    model = ray_model(choices, total, limit, modulus, points)
    step, direction, rays = model
    assert direction == (-2 * scale, 2 * scale)
    assert len(rays) == limit
    terminal = 1 << (n - 1)
    assert sorted((a // (2 * scale), c) for a, _, c in rays) == [
        (-1, -1),
        (0, -1),
        (terminal - 1, 1),
        (terminal, 1),
    ]
    assert max((w & -w).bit_length() - 1 for w in weights) < min(
        w.bit_length() - 1 for w in weights
    )

    native_by_level = interval_totals(model, total, total // 2, total // 2)[0]
    strict_total = [0, 0, 0]
    nonempty_levels = 0
    for bit in range(total.bit_length()):
        for orientation in (1, -1):
            lo, hi = strict_window(total, bit, orientation)
            window = interval_totals(model, total, lo, hi)
            nonempty_levels += window[0] > 0
            for i, value in enumerate(window):
                strict_total[i] += value
            native_by_level += interval_totals(model, total, lo, hi, p)[0]
    assert strict_total == [(1 << n) - 2, 0, (1 << n) * sum(w * w for w in weights)]
    # Independently: A/(2T) is uniform with weight two except at its endpoints.
    first_index = ((1 << n) * pow(4, -1, p)) % p
    count = 2 * (1 + (terminal - first_index) // p)
    assert first_index not in (0, terminal % p)
    assert native_by_level == interval_totals(model, total, 0, total, p)[0] == count

    pinned = choices.copy()
    signs = [0] * n
    attempts = 0
    for i in reversed(range(n)):
        for sign, value in zip((1, -1), choices[i]):
            pinned[i] = (value,)
            restricted = ray_model(pinned, total, limit, modulus, points, step=step)
            attempts += 1
            if interval_totals(restricted, total, 0, total, p)[0] > 0:
                signs[i] = sign
                break
        assert signs[i]
    word = [sign * magnitude for sign, magnitude in zip(signs, magnitudes)]
    grade = sum(x * x for x in word)
    assert (
        grade == n + 3
        and sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p == 0
    )
    print(f"{n} simultaneous live sites, {n + 3} exact grade, {1 << n} physical trials")
    print(
        f"acquired {len(rays)} numerator terms; {nonempty_levels} strict level-orientations"
    )
    print(f"native count {count}; physical witness after {attempts} prefix models")


if __name__ == "__main__":
    main()
