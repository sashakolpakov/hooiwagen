"""Two quadratic descents and an exact denominator-shrinking replay in Q(sqrt(2))."""
from fractions import Fraction
from math import isqrt, lcm
import json

from flint import fmpz_mat


# A pair (a,b) denotes a+b*sqrt(2).
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], -x[1]


def mul(x, y):
    return x[0]*y[0] + 2*x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def scale(k, x):
    return k*x[0], k*x[1]


def conjugate(x):
    return x[0], -x[1]


def abs_norm(x):
    return abs(mul(x, conjugate(x))[0])


def divide(x, y):
    a, b = mul(x, conjugate(y))
    denominator = mul(y, conjugate(y))[0]
    return Fraction(a, denominator), Fraction(b, denominator)


def dot(x, y):
    total = (0, 0)
    for a, b in zip(x, y):
        total = add(total, mul(a, b))
    return total


def product(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return [
        dot(q, [e, neg(f), neg(g), neg(h)]),
        dot(q, [f, e, h, neg(g)]),
        dot(q, [g, neg(h), e, f]),
        dot(q, [h, g, neg(f), e]),
    ]


def base(n):
    # The two fixed examples have tiny integer leaves.
    for a in range(isqrt(n), -1, -1):
        for b in range(isqrt(n-a*a), -1, -1):
            for c in range(isqrt(n-a*a-b*b), -1, -1):
                rest = n-a*a-b*b-c*c
                d = isqrt(rest)
                if d*d == rest:
                    return [(v, 0) for v in (a, b, c, d)]
    raise ArithmeticError(n)


def quadratic_descent(a):
    assert a[0] > 0 and a[0]*a[0] > 2*a[1]*a[1] and a[1] != 0
    v = abs_norm(a)
    z = base(v)
    b = 2*a[0]+2*z[0][0]
    z[0] = add(z[0], a)
    y = base(b)
    numerator = product(z, [y[0], *map(neg, y[1:])])
    denominator = (b, 0)
    assert dot(numerator, numerator) == mul(a, mul(denominator, denominator))
    return numerator, denominator


def approximate(x):
    cells = [coord for element in x for coord in element]
    m = len(cells)
    n_bound = (2**m*100*2)**(m+1)
    size = lcm(n_bound, *(c.denominator for c in cells))
    rows = [[size//n_bound, *(int(size*c) for c in cells)]]
    for i in range(m):
        row = [0]*(m+1)
        row[i+1] = size
        rows.append(row)
    vec = fmpz_mat(rows).lll(gram="exact").tolist()[0]
    q = abs(int(vec[0]))//(size//n_bound)
    assert 0 < q <= n_bound
    signs = 1 if vec[0] > 0 else -1
    z = [q*c-Fraction(signs*int(entry), size) for c, entry in zip(cells, vec[1:])]
    assert all(c.denominator == 1 for c in z)
    p = list(zip(map(int,z[::2]), map(int,z[1::2])))
    for old, new in zip(x, p):
        e = add(scale(q,old),neg(new))
        assert abs(e[0])+2*abs(e[1]) < Fraction(1,8)
    return q, p


def shrink(a, data, denominator):
    log = []
    while True:
        assert dot(data,data) == mul(a,mul(denominator,denominator))
        x = [divide(p,denominator) for p in data]
        before = abs_norm(denominator)
        q, p = approximate(x)
        if all(scale(q,z) == w for z,w in zip(x,p)):
            assert dot(p,p) == scale(q*q,a)
            return p,q,log
        qval = add(dot(p,p),neg(scale(q*q,a)))
        bil = add(dot(data,p),neg(scale(q,mul(a,denominator))))
        data = [add(mul(qval,z),neg(scale(2,mul(bil,w)))) for z,w in zip(data,p)]
        new_den = add(mul(qval,denominator),neg(scale(2*q,bil)))
        errors = [add(scale(q,z),neg(w)) for z,w in zip(x,p)]
        assert new_den == mul(denominator,dot(errors,errors))
        after = abs_norm(new_den)
        assert 0 < 256*after < before
        log.append(dict(norm_bits_before=before.bit_length(),norm_bits_after=after.bit_length()))
        denominator = new_den


if __name__ == "__main__":
    inputs = [(3,1),(5,2)]
    examples = []
    for a in inputs:
        num,den = quadratic_descent(a)
        examples.append(dict(a=a,numerators=num,denominator=den))
    a = inputs[0]
    num,den = quadratic_descent(a)
    m = 2**360+91
    u = isqrt(3*m*m),isqrt(5*m*m)
    u2 = mul(u,u)
    v = [add((m*m,0),neg(u2)),scale(2*m,u),(0,0),(0,0)]
    vd = add((m*m,0),u2)
    assert dot(v,v) == mul(vd,vd)
    inflated = mul(den,vd)
    assert inflated[1] != 0
    result,q,log = shrink(a,product(num,v),inflated)
    assert log
    print(json.dumps(dict(quadratic_examples=examples,reflections=log,final_integer_denominator=str(q),
                          final_numerators=result,check="All identities and shrink inequalities verified exactly."),indent=2))
