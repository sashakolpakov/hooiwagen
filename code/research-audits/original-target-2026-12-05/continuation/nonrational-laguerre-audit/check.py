"""Independent 256-bit check of the finite bounds and one-parameter optimum."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from flint import acb, arb, ctx

K, A, M = 200000, 62900, 1600
S, L = K + A, K + M + 1


def rational(q):
    return arb(q.numerator) / q.denominator


def log_constant(x):
    return (1 + (1-x)*(1+x).log() + x*x*x.log()/(1+x))/2


def slope(x):
    return (-(1+x).log()+1/(1+x)+(1-1/(1+x)**2)*x.log())/2


def alpha_from_log(log_c):
    return (1 + log_c/arb(2).log())/8


def optimum():
    lo, hi = Fraction(31, 100), Fraction(32, 100)
    assert slope(rational(lo)) > 0 and slope(rational(hi)) < 0
    for _ in range(160):
        mid = (lo+hi)/2
        s = slope(rational(mid))
        if s > 0:
            lo = mid
        else:
            assert s < 0
            hi = mid
    root = rational(lo).union(rational(hi))
    optimum_log = log_constant(root)
    x = rational(Fraction(629, 2000))
    fixed_log = log_constant(x)
    assert optimum_log.exp() < arb(1733611)/10**6
    assert optimum_log > fixed_log
    return {
        "u_star": root.str(43),
        "global_max_c": optimum_log.exp().str(43),
        "global_max_alpha_supremum": alpha_from_log(optimum_log).str(43),
        "u_629_2000_c": fixed_log.exp().str(55),
        "u_629_2000_alpha": alpha_from_log(fixed_log).str(55),
        "u_1_3_alpha": alpha_from_log(log_constant(rational(Fraction(1, 3)))).str(47),
        "slope_at_629_2000": slope(x).str(47),
    }


def determinant(tau):
    eta = arb(1)/200
    err = arb(2)**-170
    last = acb(0)
    sumlog = arb(0)
    for j in range(L):
        x = acb(tau, eta) - arb(2*j+A+1)/S
        if j:
            x -= arb(j*(j+A)) / S**2 / last
        last = x.mid()
        assert abs(x-last) < err
        sumlog += abs(last).log()
    return (sumlog-L*(1+err/eta).log()).union(sumlog-L*(1-err/eta).log())


def main():
    start = perf_counter()
    ctx.prec = 256
    opt = optimum()
    # Each log-factorial is evaluated directly, independently of the
    # published single-log multiplicity formula.
    common = arb(L).log() + S + sum((arb(j+1).lgamma()+arb(j+A+1).lgamma() for j in range(K+1)), arb(0))/(K+1)
    c_values = [log_constant(rational(Fraction(1, 3))).exp(), arb(17342)/10000]
    displayed = [["-125.420455016043", "-11.6095280797274"], ["1621.55307050820","1735.36399744451"]]
    bounds = []
    for tau in (1, 2):
        phi = determinant(tau)
        for i,c in enumerate(c_values):
            f = common+S*(c/S).log()+2*M*(c.log()+(phi-M*(arb(1)/200).log())/(K+1))
            assert abs(f-arb(displayed[tau-1][i])) < arb(4)/10**12
            assert (f < 0) if tau==1 else (f > 0)
            bounds.append({"tau": tau,"c": ("c0","1.7342")[i],"F": f.str(42)})
    source = Path(__file__).resolve().parents[4]/"experiments/nonrational_shift_laguerre.py"
    print(json.dumps({"checked_peer_source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                      "precision_bits": ctx.prec,"pivots": 2*L,"terms_in_direct_log_gamma_sum": 2*(K+1),
                      "bisections": 160, "F_enclosures": bounds, "unshifted": opt,
                      "seconds": perf_counter()-start},indent=2))


if __name__ == "__main__":
    main()
