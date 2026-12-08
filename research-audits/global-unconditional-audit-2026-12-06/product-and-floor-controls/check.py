"""Frozen local-product contractions and exact two-energy count controls."""
from pathlib import Path
from math import factorial, gcd
import hashlib
import json
import time
import sympy as sp

HERE = Path(__file__).resolve().parent
ZETA, T, Z = sp.symbols("zeta t z")


def reduce_field(expr, n):
    return sp.rem(sp.expand(expr), ZETA**n + 1, ZETA)


def conjugate_field(expr, n):
    return reduce_field(expr.subs(ZETA, -ZETA**(n-1)), n)


def norm_real(expr, n):
    expr = reduce_field(expr, n)
    coeff = [sp.expand(expr).coeff(ZETA, i) for i in range(n)]
    if n == 2:
        assert coeff[1] == 0
        return coeff[0]
    assert n == 4 and coeff[2] == 0 and sp.expand(coeff[1]+coeff[3]) == 0
    return sp.expand(coeff[0]**2-2*coeff[1]**2)


def rotation(n):
    j = sp.zeros(n)
    for i in range(n-1):
        j[i+1, i] = 1
    j[0, n-1] = -1
    return j


def marked(n, r, shear):
    j0 = rotation(n)
    j = sp.diag(*([j0]*r))
    base = sp.eye(n) if n == 2 else 3*sp.eye(n)+j0-j0**3
    g0 = sp.diag(*([base]*r))
    change = sp.eye(n*r)
    if shear:
        assert r >= 2
        change[:n, n:2*n] = j0
    g = change.T*g0*change
    assert j.T*g*j == g and j**n == -sp.eye(n*r)
    return g, j


def hermitian(g, j, x, y, n):
    return sp.expand(sum((x.T*g*j**k*y)[0]*ZETA**k for k in range(n)))


def pf_norm(g, j, x, n):
    orbit = sp.Matrix.hstack(*(j**k*x for k in range(n)))
    a = orbit.T*g*j**(n//2)*orbit
    assert (a.T+a).applyfunc(sp.expand) == sp.zeros(n)
    if n == 2:
        pf = a[0, 1]
    else:
        assert n == 4
        pf = a[0, 1]*a[2, 3]-a[0, 2]*a[1, 3]+a[0, 3]*a[1, 2]
    return sp.expand((-1)**((n//2)*(n//2+1)//2)*pf)


def differential(p, q, covariance, variables, degree):
    """Unnormalized p(C partial)q by explicit coefficient pairing."""
    image = covariance*sp.Matrix(variables)
    transformed = sp.Poly(sp.expand(p.xreplace(dict(zip(variables, image)))),
                          *variables)
    other = dict(sp.Poly(sp.expand(q), *variables).terms())
    result = 0
    for alpha, coeff in transformed.terms():
        assert sum(alpha) == degree or coeff == 0
        result += coeff*other.get(alpha, 0)*sp.prod(factorial(a) for a in alpha)
    return sp.expand(result)


def product_case(n, r, shear, lam):
    """Two factors; local 2r-variable contraction versus ambient expansion."""
    g, j = marked(n, r, shear)
    d = n*r
    variables = sp.symbols("x0:"+str(d))
    x = sp.Matrix(variables)
    units = [sp.eye(d)[:, i] for i in range(d)]
    shifts_u = [units[0]+units[-1], units[1]]
    shifts_v = [units[0]-units[-1], 2*units[1]]
    pu = sp.expand(sp.prod(pf_norm(g, j, x+T*u, n) for u in shifts_u))
    pv = sp.expand(sp.prod(pf_norm(g, j, x+T*v, n) for v in shifts_v))
    direct = differential(pu, pv, sp.diag(g.inv(), 1/lam),
                          (*variables, T), 2*n)/factorial(2*n)
    basis = [units[n*i] for i in range(r)]
    h = sp.Matrix(r, r, lambda a, b: hermitian(g, j, basis[a], basis[b], n))
    def rational_reduce(e):
        num, den = sp.fraction(sp.cancel(e))
        return reduce_field(num*sp.invert(den, ZETA**n+1, ZETA), n)
    hinv = h.inv().applyfunc(rational_reduce)
    w = sp.zeros(2*r)
    w[:r, r:] = n*hinv.T
    w[r:, :r] = n*hinv
    local_vars = sp.symbols("a0:"+str(2*r))
    zcol, wcol = sp.Matrix(local_vars[:r]), sp.Matrix(local_vars[r:])
    def local_product(shifts):
        f = 1
        for shift in shifts:
            u = sp.Matrix([sum(shift[n*i+k]*ZETA**k for k in range(n))
                           for i in range(r)])
            bar_u = u.applyfunc(lambda e: conjugate_field(e, n))
            f = reduce_field(f*((zcol+T*u).T*h*(wcol+T*bar_u))[0], n)
        return sp.Poly(f, T)
    fu, fv = local_product(shifts_u), local_product(shifts_v)
    local = 0
    for k in range(5):
        lk = reduce_field(differential(fu.nth(k), fv.nth(k), w,
                                      local_vars, 4-k), n)
        assert reduce_field(lk-conjugate_field(lk, n), n) == 0
        local += lk*Z**k
    coefficients = sp.Poly(norm_real(local, n), Z)
    formula = sum(factorial(k)*coefficients.nth(k)/lam**k
                  for k in range(2*n+1))/factorial(2*n)
    assert sp.simplify(direct-formula) == 0
    return {"n": n, "r": r, "factors": 2, "shear": shear,
            "lambda": str(lam), "kernel": str(sp.factor(formula)),
            "local_coefficients": [str(reduce_field(local.coeff(Z,k),n)) for k in range(5)],
            "status": "PASS"}


def floor_sum(length, a, b, modulus, stats):
    stats["calls"] += 1
    stats["max_bits"] = max(stats["max_bits"], *(abs(v).bit_length()
                                                for v in (length,a,b,modulus)))
    if length == 0:
        return 0
    qa, a = divmod(a, modulus)
    qb, b = divmod(b, modulus)
    value = qa*length*(length-1)//2+qb*length
    if a == 0:
        return value
    top = (a*(length-1)+b)//modulus
    if top == 0:
        return value
    return value+(length-1)*top-floor_sum(top, modulus, modulus-b-1, a, stats)


def count_levels(cap, h, modulus, stats):
    return (floor_sum(cap+1, -(h+1), cap, modulus, stats)
            +floor_sum(cap+1, h, 0, modulus, stats)+cap+1)


def minimum_levels(h, modulus):
    h %= modulus
    lo, hi = 0, modulus
    stats = {"calls": 0, "max_bits": 0}
    while hi-lo > 1:
        mid = (lo+hi)//2
        if count_levels(mid, h, modulus, stats) > 1:
            hi = mid
        else:
            lo = mid
    assert count_levels(hi-1, h, modulus, stats) == 1
    assert count_levels(hi, h, modulus, stats) > 1
    div = gcd(h+1, modulus)
    assert hi % div == 0
    period = modulus//div
    s = ((hi//div)*pow((h+1)//div, -1, period)) % period
    assert 0 <= s <= hi and (hi-s-h*s) % modulus == 0
    return {"h": str(h), "modulus": str(modulus), "minimum": str(hi),
            "levels": [str(s), str(hi-s)], "stats": stats}


def level_controls():
    checks = 0
    for modulus in range(1, 33):
        for h in range(modulus):
            stats = {"calls": 0, "max_bits": 0}
            for cap in range(0, 25):
                literal = sum((t-h*s) % modulus == 0 for s in range(cap+1)
                              for t in range(cap-s+1))
                assert count_levels(cap, h, modulus, stats) == literal
                checks += 1
    small = [minimum_levels(5, 16), minimum_levels(17, 32)]
    assert small[0]["minimum"] == "6" and small[1]["minimum"] == "4"
    huge = [minimum_levels(2**256-1, 2**256),
            minimum_levels(0, 2**256),
            minimum_levels(5, 2**256)]
    assert huge[0]["minimum"] == str(2**256)
    assert huge[1]["minimum"] == "1"
    assert huge[2]["minimum"] == "6"
    return {"literal_counts": checks, "small": small, "large": huge}


def main():
    start = time.perf_counter()
    result = {"status": "INCOMPLETE", "products": []}
    destination = HERE/"results.json"
    def save():
        destination.write_text(json.dumps(result, indent=2)+"\n")
    save()
    for case in [(2,2,True,sp.Rational(3,2)), (4,1,False,sp.Rational(2))]:
        result["products"].append(product_case(*case)); save()
    result["levels"] = level_controls()
    result["status"] = "PASS"
    result["seconds"] = time.perf_counter()-start
    result["source_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    save()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
