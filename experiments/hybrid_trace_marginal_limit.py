"""Certify a smooth law outside both marginal tests, using Arb interval sums.

The base equilibrium law has logarithmic energy zero. For the increasing
fractional linear map Y=k(X+t)/(1+sX), the log pairwise distance splits
into two one-variable terms and the known energy of X.
"""
from flint import arb, ctx
from marchenko_pastur_max_log import interval_parameters


def certify(parts=524288):
    ctx.prec = 110
    scale, aspect = interval_parameters()
    root = aspect.sqrt()
    gap = (1 - root)**2
    t, s = arb(-977)/100000, arb(1476)/100000
    k = arb(10513)/10000
    mean = log_mean = log_max = log_den = mass_before = arb(0)
    pi = arb.pi()
    for j in range(parts):
        theta = pi * arb(2*j+1, 1) / (2*parts)
        den = gap + 4*root*(theta/2).sin()**2
        x = scale*den
        mass = (2/(parts*den))*theta.sin()**2
        y = k*(x+t)/(1+s*x)
        log_y = y.log()
        mean += mass*y
        log_mean += mass*log_y
        log_max += mass*(mass+2*mass_before)*log_y
        log_den += mass*(1+s*x).log()
        mass_before += mass
    assert mass_before.contains(1)
    energy = (k*(1-s*t)).log() - 2*log_den
    assert mean < arb(1734768)/1000000
    assert log_mean > arb(85)/1000000 and energy > arb(106)/1000000
    assert log_max > arb(693223)/1000000 > arb(2).log()
    assert log_max < arb(693291879)/10**9
    for label, value in [('mean',mean),('log mean',log_mean),
                         ('log energy',energy),('max-log',log_max)]:
        print(label, value.lower(), value.upper())


if __name__ == '__main__':
    certify()
