"""Recover a verified graph word by signed prefixes on a pencil of residual readings."""

from functools import cache
from fractions import Fraction
from itertools import product
from math import comb, isqrt

from flint import fmpq_mat, fmpz_mat

Q = 8
H = ((1, -9), (9, 1))
SMALL_H = ((1, -1), (1, 1))
INPUT_X = (1, 1)
# Changes to the two residuals per unit x0,x1,e0,e1.
UPDATES = ((-1, -1), (1, -1), (1, 0), (0, 1))


def norm(x):
    return sum(z*z for z in x)


def apply(h, x):
    return tuple(sum(c*v for c, v in zip(row, x)) for row in h)


def power_sums(interval, order):
    lo, hi = interval
    sums = []
    for j in range(order + 1):
        diff = (hi + 1)**(j + 1) - lo**(j + 1)
        diff -= sum(comb(j+1, i)*sums[i] for i in range(j))
        value, rem = divmod(diff, j+1)
        assert not rem
        sums.append(value)
    return sums


@cache
def translations(alpha, beta, order):
    """Binomial coefficients for a digit translating r0,r1,q by az,bz,z²."""
    expand = {}
    for i in range(order+1):
        for j in range(order+1-i):
            for h in range(3):
                terms = []
                for a in range(i+1 if alpha else 1):
                    for b in range(j+1 if beta else 1):
                        coeff = comb(i,a)*comb(j,b)*alpha**a*beta**b
                        for c in range(h+1):
                            terms.append(((i-a,j-b,h-c), a+b+2*c, coeff*comb(h,c)))
                expand[i,j,h] = terms
    return expand


@cache
def raw_moments(box, order):
    table = {(0,0,0): 1}
    for interval, (a,b) in zip(box, UPDATES):
        sums = power_sums(interval, order+4)
        table = {key: sum(table.get(old, 0)*sums[k]*c for old,k,c in terms)
                 for key,terms in translations(a,b,order).items()}
    return table


@cache
def moments(box, order):
    table = raw_moments(box, order)
    if all(lo <= 0 <= hi for lo,hi in box[:2]):
        zero = raw_moments(((0,0),(0,0))+box[2:], order)
        return {key: val-zero[key] for key,val in table.items()}
    return table


def entry(m, i, j, energy, cap, sublevel):
    loss = m[i+2,j,0]+m[i,j+2,0]
    if sublevel:
        return (1+energy)*m[i,j,0]-m[i,j,1]-(1+cap)*loss
    return (1-energy**2)*m[i,j,0]+2*energy*m[i,j,1]-m[i,j,2]-loss


def features(degree):
    # For each power j, these j+1 directions span its entire pencil.
    return [(j,t) for j in range(0,degree+1,2) for t in range(j+1)]


def expansion(j,t):
    return [(j-i,i,comb(j,i)*t**i) for i in range(j+1) if t or i == 0]


def signed_form(box, degree, energy, cap, sublevel=False):
    m = moments(box, 2*degree+2)
    weights = {(i,j): entry(m,i,j,energy,cap,sublevel)
               for i in range(2*degree+1) for j in range(2*degree+1-i)}
    exps = [expansion(j,t) for j,t in features(degree)]
    return fmpz_mat([[sum(c*w*weights[i+u,j+v] for i,j,c in le for u,v,w in re)
                      for re in exps] for le in exps])


def witness(form):
    # All nonconstant features vanish on natives. Their block is NSD.
    n = form.nrows()
    pivots = []
    if n > 1:
        block = fmpz_mat([[form[i,j] for j in range(1,n)] for i in range(1,n)])
        reduced,_,rank = block.rref()
        pivots = [1+next(j for j in range(n-1) if reduced[i,j]) for i in range(rank)]
    coeff = [1]+[0]*(n-1)
    if pivots:
        base = fmpq_mat([[form[i,j] for j in pivots] for i in pivots])
        sol = base.solve(fmpq_mat([[-form[i,0]] for i in pivots]))
        for idx,i in enumerate(pivots):
            coeff[i] = sol[idx,0]
    return coeff if sum(form[0,i]*c for i,c in enumerate(coeff)) > 0 else None


def squared_polynomial(degree, coeff):
    poly = {}
    for c,(j,t) in zip(coeff,features(degree)):
        for a,b,v in expansion(j,t):
            poly[a,b] = poly.get((a,b),0) + c*v
    result = {}
    for (i,j),a in poly.items():
        for (u,v),b in poly.items():
            key = i+u,j+v
            result[key] = result.get(key,0) + a*b
    return {key:val for key,val in result.items() if val}


def independent_audit(box, a, cap, degree, sublevel=False):
    fs = features(degree)
    indices = [(0,len(fs)-1),(len(fs)//2,len(fs)-1),(1,2)] if degree else [(0,0)]
    checks = dict.fromkeys(indices,0)
    native = []
    for digits in product(*(range(lo,hi+1) for lo,hi in box)):
        x,e = digits[:2],digits[2:]
        if not any(x):
            continue
        u,v = (y-z for y,z in zip(e,apply(SMALL_H,x)))
        cost,loss = norm(digits),u*u+v*v
        if loss == 0:
            native.append(cost)
        guard = 1+a-cost-(cap+1)*loss if sublevel else 1-(cost-a)**2-loss
        for i,j in indices:
            d,t = fs[i]
            h,s = fs[j]
            checks[i,j] += guard*(u+t*v)**d*(u+s*v)**h
    return checks,native


def single_projection_audit(box, degree, a, cap):
    """Certify that no single real slope has a positive witness at this degree."""
    from sympy import Poly, oo, symbols

    m = moments(box, 2*degree+2)
    vals = {(i,j): entry(m,i,j,a,cap,False)
            for i in range(2*degree+1) for j in range(2*degree+1-i)}
    def one(slope):
        powers = [(expansion(j,slope) if slope is not None else [(0,j,1)])
                  for j in range(0,degree+1,2)]
        return fmpz_mat([[sum(z*w*vals[i+k,j+l] for i,j,z in x for k,l,w in y)
                          for y in powers] for x in powers])
    hz = one(0)
    for size in range(1, hz.nrows()+1):
        minor = fmpz_mat([[hz[i,j] for j in range(size)] for i in range(size)])
        assert (-1)**size * minor.det() > 0
    # The determinant degree is bounded by twice the sum of the feature degrees.
    max_degree = 2*sum(range(0,degree+1,2))
    values = [int(one(t).det()) for t in range(max_degree+1)]
    t = symbols("t")
    p, basis = Poly(0,t,domain="QQ"), Poly(1,t,domain="QQ")
    for i in range(max_degree+1):
        p += values[0]*basis
        values = [b-a for a,b in zip(values,values[1:])]
        basis = (basis*Poly(t-i,t,domain="QQ")).mul_ground(Fraction(1,i+1))
    assert p.degree() == max_degree and p.count_roots(-oo,oo) == 0
    assert witness(one(None)) is None
    # Odd features decouple by central symmetry and vanish on every native.
    return max_degree


def run():
    initial_e = tuple((y+Q//2) % Q-Q//2 for y in apply(H,INPUT_X))
    cap = norm(INPUT_X)+norm(initial_e)
    forms = 0
    for degree in range(0,13,2):
        for a in range(1,cap+1):
            radius = isqrt(a)
            box = ((-radius,radius),)*4
            # In H modulo Q the row l1 norm is 2. The residual carry
            # relative to SMALL_H is zero when both x,e fit this box.
            assert 3*radius < Q
            mat = signed_form(box,degree,a,cap)
            forms += 1
            coeff = witness(mat)
            if coeff is None:
                continue
            polynomial = squared_polynomial(degree,coeff)
            def price(domains):
                m = moments(domains,2*degree+2)
                return sum(c*entry(m,i,j,a,cap,False) for (i,j),c in polynomial.items())
            selected = list(box)
            current = price(box)
            assert current > 0
            queries = skipped = 0
            for i,(lo,hi) in enumerate(selected):
                while lo < hi:
                    mid = (lo+hi)//2
                    probe = selected.copy()
                    probe[i] = lo,mid
                    left = price(tuple(probe))
                    queries += 1
                    if left > 0:
                        hi,current = mid,left
                    else:
                        lo,current = mid+1,current-left
                        skipped += 1
                    selected[i] = lo,hi
            digits = tuple(lo for lo,hi in selected)
            assert current == price(tuple(selected)) and current > 0
            x,e = digits[:2],digits[2:]
            raw = apply(H,x)
            carries = tuple((y-z)//Q for y,z in zip(e,raw))
            assert any(x) and norm(digits)==a and any(carries)
            assert all(y-z-Q*w==0 for y,z,w in zip(e,raw,carries))
            # Only now check the signed Gram entries and the first shell by enumeration.
            sub = signed_form(box,degree,a,cap,True)
            count = 0
            for is_sub,form in ((False,mat),(True,sub)):
                direct,_ = independent_audit(box,a,cap,degree,is_sub)
                for key,val in direct.items():
                    assert form[key]==val
                    count += 1
            det_degree = single_projection_audit(box,degree,a,cap)
            states = {}
            def follow(domains, weight):
                for i,(lo,hi) in enumerate(domains[:2]):
                    if lo==hi:
                        continue
                    mid = (lo+hi)//2
                    branches = []
                    for interval in ((lo,mid),(mid+1,hi)):
                        child = list(domains)
                        child[i] = interval
                        child = tuple(child)
                        mass = Fraction(str(price(child)))
                        if mass>0:
                            branches.append((child,mass))
                    total = sum(m for _,m in branches)
                    assert total>0
                    for child,mass in branches:
                        follow(child,weight*mass/total)
                    return
                key = tuple(lo for lo,hi in domains[:2])
                error = tuple((z+Q//2)%Q-Q//2 for z in apply(H,key))
                assert any(key) and norm(key)+norm(error)==a
                states[key]=weight
            follow(box,Fraction(1))
            assert sum(states.values())==1
            alias_x,alias_e = (1,0),(1,0)
            alias_r = tuple(y-z for y,z in zip(alias_e,apply(SMALL_H,alias_x)))
            assert norm(alias_x)+norm(alias_e)==2 and alias_r==(0,-1)
            _,occupied = independent_audit(((-isqrt(cap),isqrt(cap)),)*4,a,cap,0)
            assert min(occupied)==a
            print(f"Q={Q} input_cap={cap} first_degree={degree} forms={forms} "
                  f"slopes={degree+1} features={len(coeff)} "
                  f"nonzero_coeffs={sum(bool(c) for c in coeff)} "
                  f"prefix_tests={queries} skipped={skipped} mixed_gram_checks={count} "
                  f"single_slope_det_degree={det_degree} real_det_roots=0 "
                  f"x={x} e={e} carries={carries} minimum={a} "
                  f"clean_support={len(states)} clean_ground_mass={sum(states.values())}")
            return
    raise AssertionError("degree menu missed")


if __name__ == "__main__":
    run()
