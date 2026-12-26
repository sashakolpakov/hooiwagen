"""Module reduction prototype for cyclic Construction-A at q=3329.

Lambda_S = {v in Z^n : vhat_j = 0 for j in S}, n | 3328 (x^n-1 splits mod q).
Module basis over R=Z[x]/(x^n-1): (g, q) where g = prod_{j in S} (x - r_j) mod q,
centered lift. Exact R-valued Gram-Schmidt over Q(x) with Fraction polys:
mu = <b2,b1>_R / <b1,b1>_R, coeff-wise rounding (exact Babai analogue).
No floating point anywhere. Usage: python module_reduce.py N SEED ROUNDS
"""
import sys, random, time
from fractions import Fraction

Q = 3329

def prim_root(n):
    def order(x):
        o = Q - 1
        for qq in (2, 13):
            while o % qq == 0 and pow(x, o // qq, Q) == 1:
                o //= qq
        return o
    g = next(g for g in range(2, Q) if order(g) == Q - 1)
    return pow(g, (Q - 1) // n, Q)

def polymod_mul(a, b, n):
    c = [Fraction(0)] * n
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj:
                c[(i + j) % n] += ai * bj
    return c

def polymod_inv(a, n):
    # inverse of a in Q[x]/(x^n-1) via extended Euclid (a is a unit here)
    mod = [Fraction(0)] * (n + 1)
    mod[0] = Fraction(-1); mod[n] = Fraction(1)
    def deg(p):
        d = len(p) - 1
        while d > 0 and p[d] == 0:
            d -= 1
        return d
    def divmodp(a, b):
        a = list(a); db = deg(b); q = [Fraction(0)] * max(1, len(a))
        while deg(a) >= db and any(a):
            d = deg(a) - db
            coef = a[deg(a)] / b[db]
            if len(q) <= d: q += [Fraction(0)] * (d + 1 - len(q))
            q[d] = coef
            for i in range(db + 1):
                a[i + d] -= coef * b[i]
        return q, a[:db]
    def sub(a, b):
        m = max(len(a), len(b))
        a = a + [Fraction(0)] * (m - len(a)); b = b + [Fraction(0)] * (m - len(b))
        return [x - y for x, y in zip(a, b)]
    def mulp(a, b):
        if not any(a) or not any(b): return [Fraction(0)]
        c = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y: c[i + j] += x * y
        return c
    r0, r1 = list(a), list(mod)
    s0, s1 = [Fraction(1)], [Fraction(0)]
    while any(r1):
        q, r = divmodp(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, sub(s0, mulp(q, s1))
    # r0 is constant gcd; inverse = s0 / r0[0]
    inv = [c / r0[0] for c in s0]
    return (inv + [Fraction(0)] * n)[:n]

def inner_R(f, h, n):
    # <f,h>_R[k] = sum_i f_i * h_{i-k}  (cyclic autocorrelation)
    c = [Fraction(0)] * n
    for i in range(n):
        if f[i] == 0: continue
        for k in range(n):
            c[k] += f[i] * h[(i - k) % n]
    return c

def norm2(f):
    return sum(x * x for x in f)

def round_poly(p):
    out = []
    for x in p:
        fl = x.numerator // x.denominator
        r = x - fl
        out.append(fl + 1 if r > Fraction(1, 2) else fl)
    return [Fraction(v) for v in out]

def main():
    n = int(sys.argv[1]); seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    rounds = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    rng = random.Random(seed)
    r0 = prim_root(n)
    roots = [pow(r0, j, Q) for j in range(n)]
    S = sorted(rng.sample(range(n), n // 2))
    # g = prod_{j in S} (x - r_j) over F_q, centered lift
    g = [1]
    for j in S:
        ng = [0] * (len(g) + 1)
        for i, c in enumerate(g):
            ng[i] = (ng[i] - c * roots[j]) % Q
            ng[i + 1] = (ng[i + 1] + c) % Q
        g = ng
    g = [Fraction(c if c <= Q // 2 else c - Q) for c in (g + [0] * n)[:n]]
    qpoly = [Fraction(Q)] + [Fraction(0)] * (n - 1)
    b1, b2 = g, qpoly
    print(f'n={n} seed={seed} |S|={len(S)} init norms: {norm2(b1)} {norm2(b2)}', flush=True)
    GH2 = n / (2 * 3.141592653589793 * 2.718281828459045) * Q ** (2 * (n // 2) / n)
    print(f'GH^2 ~ {GH2:.0f}', flush=True)
    for rd in range(rounds):
        t = time.time()
        for (x, y, name) in [(1, 2, 'b2-=round(mu21)b1'), (2, 1, 'b1-=round(mu12)b2')]:
            bx, by = (b1, b2) if x == 1 else (b2, b1)
            mu = polymod_mul(inner_R(by, bx, n), polymod_inv(inner_R(bx, bx, n), n), n)
            red = polymod_mul(round_poly(mu), bx, n)
            by_new = [by[i] - red[i] for i in range(n)]
            if x == 1: b2 = by_new
            else: b1 = by_new
        print(f'round {rd}: norms {norm2(b1)} {norm2(b2)} wall={time.time()-t:.1f}s', flush=True)
    # small combos: b1 + x^s b2 and b2 + x^s b1 for all shifts s (isometry orbits)
    def shift(p, s):
        return [p[(i - s) % n] for i in range(n)]
    best = min(norm2(b1), norm2(b2))
    for s in range(n):
        sb2 = shift(b2, s); sb1 = shift(b1, s)
        for sg in (1, -1):
            best = min(best, norm2([b1[i] + sg * sb2[i] for i in range(n)]),
                       norm2([b2[i] + sg * sb1[i] for i in range(n)]))
    print(f'best small-combo norm^2 = {best}', flush=True)

if __name__ == '__main__':
    main()
