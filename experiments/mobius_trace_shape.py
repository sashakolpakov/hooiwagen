"""Normalized Mobius transform of the Marchenko-Pastur equilibrium law.

Uses python-flint and interval_parameters from the adjacent maximum-log replay.
Let X be that law at u*, c* and let W0=(X-1/100)/(1+3X/200).
We use W=W0/exp(E log W0), which has E log W=0 exactly. At the
optimizing parameter, L(X)=-(1+u*)l'(u*)=0 and E(X)+u*L(X)=0, with
L denoting mean log and E logarithmic energy (HYBRID_TRACE_STABILITY.md).
For a strictly increasing transform with t=-1/100 and s=3/200, the
difference identity W0(x)-W0(y)=(1-st)(x-y)/((1+sx)(1+sy))
then gives the formula for energy below without any singular quadrature.
For the product observable, reverse equal-mass quantile cells. The
two right-endpoint bounds dominate all products realized in paired cells.
"""

from flint import arb, ctx

from marchenko_pastur_max_log import interval_parameters


def certify_shape(parts, quantiles):
    c, y = interval_parameters()
    root = y.sqrt()
    base = (1 - root) ** 2
    pi = arb.pi()
    t, s = -arb(1)/100, arb(3)/200
    assert c*base+t > 0 and 1-s*t > 0
    # W0=(X+t)/(1+sX) is strictly increasing over the whole support.
    mass_before, logplus, logden, logmax, mean_raw = [arb(0) for _ in range(5)]
    quantile_upper = []
    cutoff = arb(1)/quantiles
    for j in range(parts):
        theta = pi*arb(2*j+1, 1)/(2*parts)
        den = base+4*root*(theta/2).sin()**2
        mass = (2/(parts*den))*theta.sin()**2
        x = c*den
        lp, ld = (x+t).log(), (1+s*x).log()
        logplus += mass*lp
        logden += mass*ld
        raw = (x+t)/(1+s*x)
        mean_raw += mass*raw
        logmax += (lp-ld)*mass*(mass+2*mass_before)
        mass_before += mass
        # If the lower cumulative mass exceeds q/B, the right end of
        # this cell bounds the q/B quantile. For q=B use the support end.
        while len(quantile_upper) < quantiles-1 and mass_before >= cutoff:
            quantile_upper.append(raw.upper())
            cutoff = arb(len(quantile_upper)+1)/quantiles
    assert mass_before.contains(1) and len(quantile_upper) == quantiles-1
    top_x = c*(1+root)**2
    quantile_upper.append(((top_x+t)/(1+s*top_x)).upper())
    log_g = logplus-logden
    normalizer = log_g.exp()
    # E(X)=0 at the optimizing u. The Mobius difference factors exactly.
    energy = (1-s*t).log()-logplus-logden
    j_gap = logmax-log_g-arb(2).log()
    mean = mean_raw/normalizer
    products = [a*b/normalizer**2 for a,b in zip(quantile_upper, reversed(quantile_upper))]
    upper_mean = sum(products,arb(0))/quantiles
    upper_max = max(p.upper() for p in products)
    return energy,j_gap,mean,upper_mean,upper_max


if __name__ == "__main__":
    ctx.prec = 100
    energy,j_gap,mean,upper_mean,upper_max = certify_shape(2**19,256)
    assert energy > arb(1)/10000
    assert j_gap > arb(1)/10000
    assert arb(1734)/1000 < mean < arb(1735)/1000
    assert upper_mean < arb(6)/5 and upper_max < arb(9)/5
    for name,val in (("logarithmic energy",energy),("log-maximum minus log 2",j_gap),
                     ("mean",mean)):
        print(name, val.lower(), val.upper())
    print("countermonotone product mean at most",upper_mean.upper())
    print("countermonotone product maximum at most",upper_max)
