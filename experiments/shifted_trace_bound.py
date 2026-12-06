"""Certify the rational-shift Laguerre bound and the degree-64 minimum."""

from flint import acb, arb, ctx

from trace_bound_certificates import check_split_ideal


def shifted_log_bound():
    """Return a rigorous upper bound for F using midpoint pivots."""
    ctx.prec = 96
    k, a, m = 200000, 62900, 1600
    s = k + a
    dimension = k + m + 1
    eta = arb(1) / 200
    ratio = arb(17342) / 10000
    spectral_point = acb(1, eta)
    pivot = acb(1)
    log_product = arb(0)
    tolerance = arb(2) ** -70
    for j in range(dimension):
        enclosure = spectral_point - arb(2 * j + a + 1) / s
        if j:
            enclosure -= arb(j * (j + a)) / (s * s) / pivot
        pivot = enclosure.mid()
        assert (enclosure - pivot).abs_upper() < tolerance
        log_product += abs(pivot).log()

    log_determinant_upper = log_product - dimension * (1 - tolerance / eta).log()
    log_factorials = arb(0)
    for j in range(1, s + 1):
        multiplicity = max(k + 1 - j, 0) + min(k + 1, s + 1 - j)
        log_factorials += multiplicity * arb(j).log()
    base = arb(dimension).log() + s + (k + a) * (ratio / s).log()
    base += log_factorials / (k + 1)
    shift = 2 * m * (ratio.log() + (log_determinant_upper - m * eta.log()) / (k + 1))
    return base + shift


if __name__ == "__main__":
    bound = shifted_log_bound()
    assert bound < -arb(1160952) / 100000
    print(f"shifted_squared_log_bound_upper={bound}")
    check_split_ideal(64, 44_337_281, 3)
