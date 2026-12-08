"""All-couplings certificate for the specified bounded Möbius marginal.

Requires python-flint (validated with 0.9.0). Run with ordinary Python, so
assertions are enabled. All numerical decisions use outward-rounded Arb balls.
The script is standalone and does not load any repository source or input.

Let P=E[YY_tau] for any coupling of this marginal, and Pmin for its antitone
quantile coupling. Write T=log(Y), U=log(Y_tau), S=T-U and let primed letters
denote the independent copy of the pair. Set
  J=E log max(Y,Y'), delta=J-E T-(1/4)E|S-S'|.
On support [a,b] the survival-copula inequality gives
  P <= Pmin + ((b^2-a^2)/2) sqrt(log(b/a) delta).

Indeed, on log coordinates let p=Pr(T>s), q=Pr(U>t) and let H be the joint
survival probability minus max(0,p+q-1), its antitone value. Canceling the
marginals in the product layer-cake identity gives P-Pmin=int exp(s+t) H.
For the two independent pairs write dT=T-T' and dU=U-U'. Then
  delta = (1/2) E[min(|dT|,|dU|) 1_{dT*dU>0}].
The differences are bounded by M=log(b/a), so
  M delta >= (1/2) E[|dT*dU| 1_{dT*dU>0}]
           = int H (H + |1-p-q|) >= int H^2.
The middle integral uses the product of the upper-right and lower-left
quadrant probabilities at the thresholds. Cauchy-Schwarz proves the bound.
A log line score E T+(1/4)E|S-S'| >= log(2) implies delta <= J-log(2).
The product log-energy estimates in the separate numerical study play no role.
"""

import flint
from flint import arb, ctx


def critical_parameters():
    # log c is strictly concave for 0<u<1, its derivative is negative for
    # u>=1, and its endpoint derivative at zero is positive. In fact
    # (log c)''=log(u)/(1+u)^3. These two signs enclose the global optimizer.
    def derivative(u):
        return (-(1 + u).log() + 1 / (1 + u)
                + (1 - 1 / (1 + u)**2) * u.log()) / 2

    left = arb(31448086940763459) / 10**17
    right = arb(31448086940763460) / 10**17
    assert derivative(left) > 0 and derivative(right) < 0
    u = left.union(right)
    log_c = (1 + (1-u)*(1+u).log() + u**2*u.log()/(1+u)) / 2
    return log_c.exp(), 1 / (1+u)


def mobius(x):
    return (arb(10513)/10000) * (x-arb(977)/100000) / (1+arb(1476)/100000*x)


def support_and_angular_law():
    c, aspect = critical_parameters()
    root = aspect.sqrt()
    gap = (1-root)**2
    a = mobius(c*gap)
    b = mobius(c*(1+root)**2)
    assert a > 0 and a < b
    # Increasing denominator coordinate and increasing Mobius map make this
    # angular order the same as the order of Y.
    return c, root, gap, a, b


def log_max(parts):
    c, root, gap, _, _ = support_and_angular_law()
    pi = arb.pi()
    mass_before = arb(0)
    result = arb(0)
    for i in range(parts):
        th = pi * arb(2*i+1, 1) / (2*parts)
        den = gap + 4*root*(th/2).sin()**2
        mass = (2/(parts*den)) * th.sin()**2
        value = mobius(c*den).log()
        # P(cell i contains max) = p_i^2 + 2 p_i (sum of earlier p's).
        result += value*mass*(mass+2*mass_before)
        mass_before += mass
    assert mass_before.contains(1)
    return result


def antitone_upper(parts, bins):
    c, root, gap, _, b = support_and_angular_law()
    pi = arb.pi()
    cdf = arb(0)
    k = 1
    upper = [arb(0)]  # Only quantiles 1/bins, ..., 1 are used.
    for i in range(parts):
        th = pi * arb(2*i+1, 1) / (2*parts)
        den = gap + 4*root*(th/2).sin()**2
        cdf += 2/(parts*den) * th.sin()**2
        # If the whole CDF interval exceeds k/bins, the upper endpoint of
        # this angle cell supplies a genuine upper bound on that quantile.
        while k < bins and cdf > arb(k)/bins:
            end = pi*(i+1)/(2*parts)
            upper.append(mobius(c*(gap+4*root*end.sin()**2)).upper())
            k += 1
    assert cdf.contains(1)
    while k <= bins:
        upper.append(b.upper())
        k += 1
    assert len(upper) == bins+1
    # On each quantile bin both factors are positive and each is bounded
    # above by its own larger endpoint, even though their orders are opposite.
    return sum((upper[i+1]*upper[bins-i] for i in range(bins)), arb(0)) / bins


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable certificate assertions.")
    print("python-flint", flint.__version__)
    ctx.prec = 110
    J = log_max(524288)
    J_cap = arb(693291879)/10**9
    assert arb(2).log() < J < J_cap

    ctx.prec = 100
    _, _, _, a, b = support_and_angular_law()
    Pmin_upper = antitone_upper(32768, 4096)
    factor = (b**2-a**2)/2 * (b/a).log().sqrt()
    bound = Pmin_upper + factor * (J_cap-arb(2).log()).sqrt()
    assert a > arb(1948164507951222)/10**17
    assert b < arb(5853111917825730)/10**15
    assert Pmin_upper < arb(1150506961)/10**9
    assert factor < arb(40914421806)/10**9
    assert bound < arb(1642669261)/10**9 < arb(17)/10

    print("support endpoints, outward", a.lower(), b.upper())
    print("J enclosure (524288 angle cells)", J.lower(), J.upper())
    print("antitone product upper (32768 angle cells, 4096 quantile bins)", Pmin_upper.upper())
    print("survival-copula factor upper", factor.upper())
    print("product upper when log line score >= log(2)", bound.upper())
    print("certified: P < 1.642669261 < 1.7")


if __name__ == '__main__':
    main()
