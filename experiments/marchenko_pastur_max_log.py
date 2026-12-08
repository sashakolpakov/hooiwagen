"""Arb enclosure of the logarithm of the larger of two independent MP samples.

The objective log c(u) and its unique interior maximizer are derived in
research-audits/original-target-2026-12-05/continuation/TRACE_CONSTANT_PARAMETER_AUDIT.md.
Its second derivative is log(u)/(1+u)^3. The exact derivative signs below
locate that maximizer, and the quadrature uses the entire resulting interval.
With theta in [0, pi], the random variable is c*(1+y-2*sqrt(y)*cos(theta)),
with probability density 2*sin(theta)^2/(pi*(1+y-2*sqrt(y)*cos(theta))).
The code encloses the integrand and the mass on every cell using python-flint.
"""

from flint import arb, ctx


def log_threshold(u):
    return (1 + (1 - u) * (1 + u).log() + u**2 * u.log() / (1 + u)) / 2


def threshold_derivative(u):
    return (-(1 + u).log() + 1 / (1 + u) + (1 - 1 / (1 + u)**2) * u.log()) / 2


def interval_parameters():
    low, high = arb(31448086940763459) / 10**17, arb(31448086940763460) / 10**17
    assert threshold_derivative(low) > 0 and threshold_derivative(high) < 0
    u = low.union(high)
    c = log_threshold(u).exp()
    assert arb(173361051698) / 10**11 < c < arb(173361051699) / 10**11
    y = 1 / (1 + u)
    assert c * (1 - y.sqrt())**2 > arb(1)/50
    assert c * (1 + y.sqrt())**2 < arb(62)/10
    assert arb(75)/100 < (1 + u) / c < arb(76)/100
    return c, y


def enclose(parts):
    c, y = interval_parameters()
    root = y.sqrt()
    gap = (1 - root) ** 2
    mass_before, result = arb(0), arb(0)
    pi = arb.pi()
    for j in range(parts):
        # theta ranges over a whole cell, including both endpoints.
        theta = pi * arb(2*j + 1, 1) / (2*parts)
        den = gap + 4 * root * (theta/2).sin()**2
        log_x = (c * den).log()
        mass = (2 / (parts * den)) * theta.sin()**2
        # X grows with theta. The maximum is in this cell when both samples
        # are here, or one is here and the other lies in an earlier cell.
        result += log_x * mass * (mass + 2 * mass_before)
        mass_before += mass
    assert mass_before.contains(1)
    return result


if __name__ == "__main__":
    ctx.prec = 100
    value = enclose(524288)
    lower = arb(6879) / 10000
    upper = arb(6881) / 10000
    assert lower < value < upper < arb(2).log() - arb(1)/200
    cap = arb(17336105175) / 10**10
    c, _ = interval_parameters()
    D = cap - c + arb(1)/10**9
    assert upper + 34 * D.sqrt() + arb(4)/(2000 * arb(1).exp()) < arb(2).log() - arb(1)/500
    cap = arb(1733611) / 10**6
    D = cap - c + arb(1)/10**8
    assert D < arb(5)/10**7
    radial = upper + 2*(arb(5)/10**7*(arb(4096).log()-lower)).sqrt() + 2*cap/(4096*arb(1).exp())
    assert radial < arb(2).log() - arb(1)/1250
    cap = arb(1733615) / 10**6
    S = (arb(76)/100)*(cap - arb(173361051698)/10**11) + arb(1)/10**8
    guarded = upper + 2*(S*(arb(9).log()-lower)).sqrt() + S
    assert guarded < arb(2).log() - arb(1)/2500
    print("c* enclosure:", c.lower(), c.upper())
    print("E log max enclosure:", value.lower(), value.upper())
    print("Certified: 0.6879 < E log max < 0.6881 < log 2 - 1/200.")
    print("Upper stability bound at cap 1.733615:", guarded.upper())
