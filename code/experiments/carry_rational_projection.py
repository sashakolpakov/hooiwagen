"""Recover raw residue coefficients from blinded differential Padé samples.

Requires python-flint. The solver receives only jets, the raw degree bound
and a trial degree cap. The large register has two physical low-bit pins.
"""

from itertools import product
from math import isqrt
from time import perf_counter

from flint import nmod_mat, nmod_poly


def monomial(p):
    return nmod_poly([0, 1], p)


def geometric(ratio, count, modulus, p):
    """Return 1 + ratio + ... + ratio**(count-1) by binary concatenation."""
    total = nmod_poly([], p)
    power = block_sum = nmod_poly([1], p)
    block_power = ratio
    while count:
        if count & 1:
            total = (total + power * block_sum) % modulus
            power = power * block_power % modulus
        block_sum = block_sum * (1 + block_power) % modulus
        block_power = block_power**2 % modulus
        count //= 2
    return total


def odd_register_jets(p, point, size):
    """Score r+s+c(2p+3), 0<=r,s<p, c binary; require r,s both odd."""
    eps = monomial(p)
    modulus = eps**size
    unit = eps + point
    odd = unit * geometric(unit**2, (p - 1) // 2, modulus, p) % modulus
    return ((1 + pow(unit, 2 * p + 3, modulus)) * odd**2) % modulus


def native_jets(p, point, size):
    """n=4, omega=2, exact grade 5, first physical digit strictly negative."""
    eps = monomial(p)
    modulus = eps**size
    unit = eps + point
    inverse = unit.xgcd(modulus)[1] % modulus
    zero = nmod_poly([], p)
    dp = [zero + 1] + [zero] * 5
    for site, weight in enumerate((1, 2, 4, 8)):
        fresh = [zero] * 6
        for digit in range(-isqrt(5), isqrt(5) + 1):
            if site == 0 and digit >= 0:
                continue
            term = pow(unit if digit >= 0 else inverse, weight * abs(digit), modulus)
            for energy in range(digit**2, 6):
                fresh[energy] = (fresh[energy] + term * dp[energy - digit**2]) % modulus
        dp = fresh
    return dp[5] * pow(unit, 2 * p, modulus) % modulus


def fit_at(oracle, p, point, degree, size):
    columns_count = 2 * (degree + 1)
    source = oracle(p, point, size)
    eps = monomial(p)
    modulus = eps**size
    unit = eps + point
    powers = [pow(unit, j, modulus) for j in range(degree + 1)]
    columns = [v * source % modulus for v in powers] + [-v for v in powers]
    # Taylor rows differ from Euler Wronskian rows by an invertible triangular
    # matrix: point != 0 and all derivative orders are strictly below p.
    matrix = nmod_mat(size, columns_count,
                      [col[j] for j in range(size) for col in columns], p)
    basis, nullity = matrix.nullspace()
    for k in range(nullity):
        den = nmod_poly([int(basis[i, k]) for i in range(degree + 1)], p)
        num = nmod_poly([int(basis[i + degree + 1, k]) for i in range(degree + 1)], p)
        if den(point):
            common = den.gcd(num)
            return num // common, den // common
    return None


def series_coefficient(num, den, index, p):
    """One coefficient of num/den via even/odd Bostan–Mori reduction."""
    if index < 0:
        return 0
    while index:
        reflected = nmod_poly([int(den[j]) * (-1)**j
                               for j in range(den.degree() + 1)], p)
        upper, lower = num * reflected, den * reflected
        num = nmod_poly([int(upper[j]) for j in range(index & 1, upper.degree() + 1, 2)], p)
        den = nmod_poly([int(lower[j]) for j in range(0, lower.degree() + 1, 2)], p)
        index //= 2
    return int(num[0]) * pow(int(den[0]), -1, p) % p


def residue_at(num, den, p, z, c):
    """Read coefficient c in k[X]/(X**p-z) without forming that modulus."""
    if den.degree() == 0:
        return int(num[c]) * pow(int(den[0]), -1, p) % p
    x = monomial(p)
    remainder = (pow(x, p, den) - z) % den
    gcd, inverse, _ = remainder.xgcd(den)
    assert gcd == 1
    correction = -num * inverse % den
    a = next(i for i in range(den.degree() + 1) if den[i])
    ordinary = den.right_shift(a)
    return (series_coefficient(num - z * correction, ordinary, c + a, p)
            + series_coefficient(correction, ordinary, c + a - p, p)) % p


def at_one(samples, p):
    value = 0
    for z, y in samples:
        top = bot = 1
        for w, _ in samples:
            if w != z:
                top = top * (1 - w) % p
                bot = bot * (z - w) % p
        value += y * top * pow(bot, -1, p)
    return value % p


def recover(oracle, p, raw_bound, targets, cap):
    # Over Fp, z=point**p=point. Distinct regular points suffice to recover
    # the genuine polynomial in z. Extra probes check the displayed fits.
    grid = list(range(2, 2 + raw_bound // p + 3))
    assert grid[-1] < p - 1
    calls = 0
    for degree in range(cap + 1):
        # At these reproducible base-field probes z=point; the odd-register
        # numerator has a double zero there. Additional Taylor rows prevent
        # treating that zero as a constant-field identity at trial degree 0.
        fits = [fit_at(oracle, p, point, degree, min(p, 2 * cap + 2)) for point in grid]
        calls += len(grid)
        if all(fit is not None for fit in fits):
            break
    else:
        raise ValueError("no regular relation at the trial degrees")
    table = {}
    for c in targets:
        samples = [(z, residue_at(num, den, p, z, c))
                   for z, (num, den) in zip(grid, fits)]
        minimal = raw_bound // p + 1
        value = at_one(samples[:minimal], p)
        for start in range(1, len(grid) - minimal + 1):
            assert at_one(samples[start:start + minimal], p) == value
        table[c] = value
    shape = sorted({(num.degree(), den.degree()) for num, den in fits})
    return table, degree, shape, calls


def odd_count(p, target):
    """Independent exact triangular count of pairs of odd physical digits."""
    total = 0
    for flag in (0, 1):
        for carry in range(5):
            s = target + carry * p - flag * (2 * p + 3)
            if s % 2:
                continue
            low = max(1, s - (p - 2))
            high = min(p - 2, s - 1)
            if low <= high:
                total += (high + 1) // 2 - low // 2
    return total


def main():
    start = perf_counter()
    for p in (31, 2**61 - 1):
        targets = range(p) if p == 31 else (0, 1, 2, 3, p // 5, p // 2, p - 2, p - 1)
        table, d, shape, calls = recover(odd_register_jets, p, 4 * p + 1, targets, 7)
        assert table == {c: odd_count(p, c) % p for c in targets}
        if p == 31:
            direct = [0] * p
            for r, s, bit in product(range(1, p, 2), range(1, p, 2), (0, 1)):
                direct[(r + s + bit * (2 * p + 3)) % p] += 1
            assert table == dict(enumerate(v % p for v in direct))
        # Independent symbolic audit of the successful blinded fit: with
        # z=X**p the source equals (X-z)**2*(1+z**2*X**3)/(1-X**2)**2.
        # Numerator and denominator are generically coprime; 2*5<p. Hence a
        # lower-degree generic fit cannot exist by cross multiplication.
        assert d == 5 and shape == [(5, 4)]
        print(f"p={p} tagged_records={(p-1)**2//2} degree={d} "
              f"(num,den)={shape} jet_calls={calls} targets_checked={len(table)} "
              f"counts_at_0_last={table[0]},{table[p-1]}")

    p = 17
    targets = range(p)
    table, d, shape, calls = recover(native_jets, p, 2 * p + 20, targets, 8)
    direct = [0] * p
    for word in product(range(-2, 3), repeat=4):
        if word[0] < 0 and sum(k*k for k in word) == 5:
            direct[sum((1 << j) * v for j, v in enumerate(word)) % p] += 1
    assert table == dict(enumerate(v % p for v in direct))
    print(f"native n=4 p=17 grade=5 x0<0 physical_count={direct[0]} "
          f"degree={d} (num,den)={shape} jet_calls={calls} targets_checked={p}")
    print(f"elapsed_seconds={perf_counter()-start:.3f}")


if __name__ == "__main__":
    main()
