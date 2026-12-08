"""Two-sided Arb certificate for the shifted Laguerre determinant. Requires python-flint."""

from flint import acb, arb, ctx

K, A, M = 200000, 62900, 1600
S, L = K + A, K + M + 1


def factorial_term():
    total = arb(0)
    for j in range(1, S + 1):
        multiplicity = max(K + 1 - j, 0) + min(K + 1, S + 1 - j)
        total += multiplicity * arb(j).log()
    return total / (K + 1)


def log_determinant_bounds(tau, eta):
    tolerance = arb(2) ** -70
    evaluation = acb(tau, eta)
    pivot = acb(1)
    midpoint_sum = arb(0)
    for j in range(L):
        residual = evaluation - arb(2 * j + A + 1) / S
        if j:
            residual -= arb(j * (j + A)) / (S * S) / pivot
        pivot = residual.mid()
        assert (residual - pivot).abs_upper() < tolerance
        midpoint_sum += abs(pivot).log()
    lower = midpoint_sum - L * (1 + tolerance / eta).log()
    upper = midpoint_sum - L * (1 - tolerance / eta).log()
    return lower.union(upper)


def real_norm_at_integer(c, d):
    """Monic minpoly of ζ+ζ⁻¹ evaluated at -c for dyadic d, i.e. 2T_d(-c/2)."""
    value = -c
    while d > 1:
        value = value * value - 2
        d //= 2
    return value


def unshifted_log_limit(u):
    value = (1 + (1-u) * (1+u).log() + u*u/(1+u) * u.log()) / 2
    slope = (-(1+u).log() + 1/(1+u) + (1-1/(1+u)**2) * u.log()) / 2
    return value, slope


def main():
    ctx.prec = 112
    eta = arb(1) / 200
    c0 = (arb(1) / 2).exp() * (arb(4) / 3) ** (arb(1) / 3) * arb(3) ** (-arb(1) / 24)
    ratios = (('c0', c0), ('1.7342', arb(17342) / 10000))
    common = arb(L).log() + S + factorial_term()
    # |d/dτ log|det((τ+iη)I−J)|| ≤ L/(2η).
    lipschitz = arb(M * L) / ((K + 1) * eta)
    assert lipschitz / 30000 < 11
    for tau in (1, 2):
        logdet = log_determinant_bounds(tau, eta)
        for name, c in ratios:
            base = common + S * (c / S).log()
            bound = base + 2 * M * (c.log() + (logdet - M * eta.log()) / (K + 1))
            print(f'tau={tau} c={name} F={bound.str(15)}', flush=True)
            if tau == 1:
                assert bound < -arb(1160952) / 100000
            else:
                assert bound > 0
    left, middle, right = arb(31)/100, arb(629)/2000, arb(32)/100
    value, slope = unshifted_log_limit(middle)
    assert unshifted_log_limit(left)[1] > 0 > unshifted_log_limit(right)[1]
    assert slope < 0 and (value + slope*(left-middle)).exp() < arb(1733611)/1000000
    print(f'unshifted c(629/2000)={value.exp().str(18)}')
    p = 44_337_281
    c = 4 * p
    norm = real_norm_at_integer(c, 32)
    ratio = arb(c) * (arb(p) / norm) ** (arb(1) / 32)
    assert c0 < ratio < ratios[1][1]
    assert 2 * 30000 < c and norm > 2 * p * c
    print(f'nonrational n=64 mu={p*c} mu/g={ratio.str(17)} rational cap lower bound has {norm.bit_length()} bits')


if __name__ == '__main__':
    main()
