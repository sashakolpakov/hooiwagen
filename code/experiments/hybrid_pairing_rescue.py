"""Absolute support and countermonotone product bounds for the limiting shape."""
from flint import arb, ctx
from marchenko_pastur_max_log import interval_parameters
from hybrid_trace_marginal_limit import certify as certify_marginal


def coupling_bound(parts=131072, bins=4096):
    scale, aspect = interval_parameters()
    root = aspect.sqrt()
    first = (1-root)**2
    k,t,s = arb(10513)/10000,-arb(977)/100000,arb(1476)/100000

    def transform(x):
        return k*(x+t)/(1+s*x)

    a = transform(scale*first)
    b = transform(scale*(1+root)**2)
    total = arb(0)
    quantile_upper = []
    for j in range(parts):
        theta = arb.pi()*arb(2*j+1,1)/(2*parts)
        den = first+4*root*(theta/2).sin()**2
        total += 2*theta.sin()**2/(parts*den)
        while len(quantile_upper)<bins-1 and total >= arb(len(quantile_upper)+1)/bins:
            quantile_upper.append(transform(scale*den).upper())
    assert total.contains(1)
    # The support end bounds any remaining quantile when the enclosed
    # cumulative mass is too wide to decide its last threshold crossing.
    quantile_upper.extend([b.upper()] * (bins-len(quantile_upper)))
    anti = sum((x*y for x,y in zip(quantile_upper,reversed(quantile_upper))), arb(0))/bins
    # Outward rounded upper endpoint for J from the companion marginal certificate.
    coefficient = (b*b-a*a)/2*(b/a).log().sqrt()
    bound = anti + coefficient*(arb(693291879)/10**9-arb(2).log()).sqrt()
    assert anti < arb(1151)/1000 and bound < arb(1644)/1000
    print("countermonotone upper",anti.upper(),"all line failures: product mean upper",bound.upper())


if __name__=='__main__':
    ctx.prec = 110
    certify_marginal()
    coupling_bound()
