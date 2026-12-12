"""Exact moment certificate; the independent cyclotomic tests use Python-FLINT."""
from fractions import Fraction
from math import comb
from flint import fmpz_poly


def torus_moment(j):
    # CT |1+U+V|^(2j): choose i nonconstant factors on each side.
    return sum(comb(j, i) ** 2 * comb(2 * i, i) for i in range(j + 1))


def log_deductions(degree):
    # log GM(t) <= log(9) - deductions[k].
    moments = [torus_moment(j) for j in range(degree + 1)]
    deductions = [Fraction(0)]
    for k in range(1, degree + 1):
        deficit_moment = sum(
            Fraction((-1) ** j * comb(k, j) * moments[j], 9**j)
            for j in range(k + 1)
        )
        assert 0 < deficit_moment < 1
        deductions.append(deductions[-1] + deficit_moment / k)
    return deductions


def exp_bracket(x, degree=20):
    # Exact one-sided Taylor bounds. Successive tail ratios are <=x/(degree+2).
    assert 0 <= x < degree + 2
    total = term = Fraction(1)
    for j in range(1, degree + 1):
        term *= x / j
        total += term
    return total, total + (term * x / (degree + 1)) / (1 - x / (degree + 2))


def quadrature(nodes, derivative_nodes, moments):
    # Rational coefficients for the value/derivative functionals, determined
    # by exact integration of 1,T,...,T^d. Hermite interpolation is unique.
    size = len(moments)
    rows = [[x**j for x in nodes] + [j * x**(j - 1) for x in derivative_nodes]
            + [Fraction(moments[j])] for j in range(size)]
    for i in range(size):
        pivot = next(k for k in range(i, size) if rows[k][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for k in range(size):
            if k != i:
                rows[k] = [a - rows[k][i] * b for a, b in zip(rows[k], rows[i])]
    return [row[-1] for row in rows]


def log_bracket(x, length=48):
    # atanh series after inversion if necessary. The bound is rational.
    if x < 1:
        lo, hi = log_bracket(1 / x, length)
        return -hi, -lo
    u = (x - 1) / (x + 1)
    total = 2 * sum(u**(2 * j + 1) / (2 * j + 1) for j in range(length))
    remainder = 2 * u**(2 * length + 1) / ((2 * length + 1) * (1 - u**2))
    return total, total + remainder


def weighted_log_bracket(nodes, weights):
    lo = hi = Fraction(0)
    for x, weight in zip(nodes, weights):
        left, right = log_bracket(x)
        lo += min(weight * left, weight * right)
        hi += max(weight * left, weight * right)
    return lo, hi


def hermite_certificates():
    f = Fraction
    values = [f(1, 2), f(2), f(9, 2), f(8), f(9)]
    derivatives = values[:-1]
    coeffs = quadrature(values, derivatives, [torus_moment(j) for j in range(9)])
    w, d = coeffs[:5], coeffs[5:]
    constant = sum(a / x for a, x in zip(d, derivatives))
    assert (-w[0] + w[1] - w[2] + 3 * w[3], 2*w[2] + 2*w[4], constant) == (
        f(62606149, 334553625), f(2218711, 4956350), f(608033, 8996400))
    assert weighted_log_bracket(values, w)[1] + constant < log_bracket(f(1992, 1000))[0]

    values = [f(1, 2), f(2), f(4), f(6), f(8)]
    coeffs = quadrature(values, values, [torus_moment(j) for j in range(10)])
    w, d = coeffs[:5], coeffs[5:]
    constant = sum(a / x for a, x in zip(d, values))
    assert (-w[0] + w[1] + 2*w[2] + w[3] + 3*w[4], w[3], constant) == (
        f(584649365917, 788889024000), f(-38705, 681472), f(639898849, 2732083200))
    assert weighted_log_bracket(values, w)[1] + constant < log_bracket(f(1985, 1000))[0]

    nodes = [f(a, 100) for a in (60, 61, 247, 248, 567, 568, 828, 829)]
    weights = quadrature(nodes, [], [torus_moment(j) for j in range(8)])
    assert min(weights) > 0 and sum(weights) == 1
    for j in range(8):
        assert sum(a*x**j for a, x in zip(weights, nodes)) == torus_moment(j)
    assert weighted_log_bracket(nodes, weights)[0] > log_bracket(f(2005, 1000))[1]
    print("degree 8 Hermite bound <1.992; degree 9 bound <1.985; "
          "seven-moment comparison measure GM >2.005")


def first_resonance(n, a, b, limit):
    candidates = (
        (max(abs(u), abs(v), abs(u + v)), u, v)
        for u in range(-limit, limit + 1)
        for v in range(-limit, limit + 1)
        if (u or v) and (a * u + b * v) % n == 0
    )
    return min(candidates, default=None)


def specialized_moments(n, a, b, sign_a, sign_b, degree):
    # Compute the constant coefficient in Z[X]/(X^n+1) of each power.
    terms = ((0, 1), (a, sign_a), (b, sign_b))
    shifts = {}
    for i, left in terms:
        for j, right in terms:
            shifts[i - j] = shifts.get(i - j, 0) + left * right
    coeffs = {0: 1}
    out = [1]
    for _ in range(degree):
        product = {}
        for shift, multiplier in shifts.items():
            for i, value in coeffs.items():
                quotient, residue = divmod(i + shift, n)
                contribution = value * multiplier * (-1 if quotient % 2 else 1)
                product[residue] = product.get(residue, 0) + contribution
        coeffs = product
        out.append(coeffs.get(0, 0))
    return out


def thousandths_floor(power, exponent, upper=9001):
    # Largest k with (k/1000)^exponent <= power.
    lo, hi = 0, upper
    bound = 1000**exponent * power
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**exponent <= bound:
            lo = mid
        else:
            hi = mid
    return lo


def example(n, a, b, signs, passes, degree=40):
    rel = first_resonance(n, a, b, 70)
    assert rel and (rel[0] > degree) == passes
    phi = fmpz_poly([1] + [0] * (n - 1) + [1])
    thresholds = [torus_moment(j) for j in range(degree + 1)]
    checked = []
    for sign_a, sign_b in signs:
        powers = specialized_moments(n, a, b, sign_a, sign_b, degree)
        if passes:
            assert powers == thresholds
        f = [0] * (b + 1)
        f[0], f[a], f[b] = 1, sign_a, sign_b
        norm = abs(int(phi.resultant(fmpz_poly(f))))
        gm_bin = thousandths_floor(norm**2, n)
        if passes:
            numerator = 1991 if degree == 40 else 1992
            assert norm**2 * 1000**n < numerator**n
        else:
            assert powers != thresholds and gm_bin >= 2000
        checked.append((sign_a, sign_b, gm_bin))
    print(f"n={n} shifts=({a},{b}) first_relation={rel} signed_GM_millifloors={checked}")


if __name__ == "__main__":
    hermite_certificates()
    s = log_deductions(41)
    assert 2 * exp_bracket(s[35])[1] < 9
    assert 9 * 100000 < 199993 * exp_bracket(s[36])[0]
    assert 9 * 1000 < 1991 * exp_bracket(s[40], 16)[0]
    assert 9 * 100 < 199 * exp_bracket(s[41], 16)[0]
    print("smallest truncation below 2 is 36; k=36 gives <1.99993; "
          "k=40 gives <1.991; k=41 gives <1.99")
    signs = [(a, b) for a in (-1, 1) for b in (-1, 1)]
    example(128, 1, 28, signs, True, degree=8)
    example(2048, 1, 46, signs, True)
    example(4096, 1, 65, signs, True)
    example(512, 1, 2, [(1, -1)], False)
