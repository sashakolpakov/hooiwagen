"""Recover the n=16, p=577 first shell from unconditioned orbit power sums.

Two physical half-lanes contribute univariate power moments by syndrome.
Their binomial convolution does not construct joined words. The only full
physical shell enumeration is the independent final audit. This small fixture
was chosen by a scan for three minimizing orbits sharing a residue tag.
"""

from collections import Counter
from functools import cache
from math import comb

import numpy as np
from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from absolute_affine_tower import Place, norm, shell
from folded_anchor_windows import native_basis, reduce_rows


N, P, OMEGA = 16, 577, 400
F = N // 2
ZERO = (0,) * F
ONE = (1,) + (0,) * (F - 1)


def red(a, q):
    return tuple(x % q for x in a)


def add(a, b, q):
    return tuple((u + v) % q for u, v in zip(a, b, strict=True))


def diff(a, b, q):
    return tuple((u - v) % q for u, v in zip(a, b, strict=True))


def scale(a, c, q):
    return tuple((u*c) % q for u in a)


def val(a, t):
    for j in range(t):
        if any(x % (3**(j+1)) for x in a):
            return j
    return t


@cache
def place(t):
    return Place(N, t)


def mul(a, b, t):
    p = place(t)
    v = [0] * (2*F-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i+j] += x*y
    for j in range(len(v)-1, F-1, -1):
        v[j-F] += v[j]
        v[j-F//2] -= p.c*v[j]
    return red(v[:F], p.mod)


def power(a, k, t):
    out = ONE
    while k:
        if k & 1:
            out = mul(out, a, t)
        a = mul(a, a, t)
        k //= 2
    return out


def unit_inverse(a, t):
    assert val(a, t) == 0
    inv = power(a, (3**F-1) * 3**(t-1) - 1, t)
    assert mul(inv, a, t) == ONE
    return inv


def poly_value(c, x, t):
    value = ZERO
    for coef in reversed(c):
        value = add(mul(value, x, t), coef, 3**t)
    return value


def base_roots(coeffs):
    poly = fmpz_mod_poly_ctx(3)
    u = poly.gen()
    field = fq_default_ctx(modulus=u**F + u**(F//2) - 1, var="u")
    ctx = fq_default_poly_ctx(field)
    p = ctx([field(list(red(c, 3))) for c in coeffs])
    assert p
    out = []
    for root, multiplicity in p.roots():
        digits = list(map(int, root.to_list()))
        out.append((tuple(digits + [0] * (F-len(digits))), int(multiplicity)))
    return sorted(out)


def lift_simple(c, seed, precision, work):
    if precision == 1:
        return seed
    derivative = [scale(a, j, 3) for j, a in enumerate(c) if j]
    inv = unit_inverse(poly_value(derivative, seed, 1), 1)
    root = seed
    for j in range(1, precision):
        old = 3**j
        err = poly_value(c, root, j+1)
        assert all(z % old == 0 for z in err)
        delta = mul(tuple((-z//old) % 3 for z in err), inv, 1)
        root = add(root, scale(delta, old, 3*old), 3*old)
        work["simple Hensel steps"] += 1
    assert not any(poly_value(c, root, precision))
    return root


@cache
def lane(n, phase, energy):
    data = np.asarray(shell(n, energy), dtype=np.int64)
    weights = np.asarray([pow(OMEGA, phase + 2*j, P) for j in range(n)])
    return data, data @ weights % P


def grade_count(e, work):
    total = 0
    for left in range(e+1):
        _, a = lane(F, 0, left)
        _, b = lane(F, 1, e-left)
        ca = np.bincount(a, minlength=P)
        cb = np.bincount((-b) % P, minlength=P)
        total += int(ca @ cb)
        work["count-only syndrome slots"] += P
    return total


def lane_moments(phase, energy, order, t, work):
    p = place(t)
    data, labels = lane(F, phase, energy)
    vals = data @ np.array(p.basis[phase::2], dtype=np.int64) % p.mod
    index = np.argsort(labels)
    keys, first = np.unique(labels[index], return_index=True)
    vals = vals[index]
    # Every power update is a matrix-vector product by the fixed row value.
    units = list(np.eye(F, dtype=np.int64))
    table = np.asarray([[mul(tuple(map(int, e)), tuple(map(int, v)), t)
                         for e in units] for v in vals], dtype=np.int64)
    assert F * p.mod**2 < 2**63 and len(vals)*p.mod < 2**63
    current = np.repeat(np.array([ONE], dtype=np.int64), len(vals), axis=0)
    out = np.empty((len(keys), order+1, F), dtype=np.int64)
    for i in range(order+1):
        out[:,i,:] = np.add.reduceat(current, first, axis=0) % p.mod
        if i < order:
            current = np.einsum("ni,nij->nj", current, table) % p.mod
    work["half-lane records given power moments"] += len(vals)
    work["half-record field power updates"] += len(vals)*order
    work["stored syndrome-power field entries"] += len(keys)*(order+1)
    return {int(k): slot for k, slot in zip(keys, out, strict=True)}


def joined_moments(grade, orbit_count, t, work):
    q = 3**t
    js = list(range(2*orbit_count))
    order = 2*N * js[-1]
    sums = [ZERO for _ in js]
    for e in range(grade+1):
        left = lane_moments(0, e, order, t, work)
        right = lane_moments(1, grade-e, order, t, work)
        for key, a in left.items():
            b = right.get((-key) % P)
            if b is None:
                continue
            work["matched syndrome bucket pairs"] += 1
            for j in js:
                k = 2*N*j
                for i in range(k+1):
                    term = mul(tuple(map(int, a[i])), tuple(map(int, b[k-i])), t)
                    sums[j] = add(sums[j], scale(term, comb(k, i), q), q)
                    work["binomial field contractions"] += 1
    return [scale(v, pow(2*N, -1, q), q) for v in sums]


def recurrence(s, t):
    q, r = 3**t, len(s)//2
    a = [[s[i+j] for j in range(r)] for i in range(r)]
    rhs = [scale(s[r+i], -1, q) for i in range(r)]
    right = [[ONE if i == j else ZERO for j in range(r)] for i in range(r)]
    exponents = []
    for k in range(r):
        exp, i, j = min((val(a[i][j],t),i,j) for i in range(k,r) for j in range(k,r))
        assert exp < t
        exponents.append(exp)
        a[k], a[i] = a[i], a[k]
        rhs[k], rhs[i] = rhs[i], rhs[k]
        for rows in (a, right):
            for row in rows:
                row[k], row[j] = row[j], row[k]
        inv = unit_inverse(tuple(x//3**exp for x in a[k][k]), t)
        a[k] = [mul(x, inv, t) for x in a[k]]
        rhs[k] = mul(rhs[k], inv, t)
        for i in range(k+1,r):
            z = tuple(x//3**exp for x in a[i][k])
            a[i] = [diff(x,mul(z,y,t),q) for x,y in zip(a[i],a[k])]
            rhs[i] = diff(rhs[i],mul(z,rhs[k],t),q)
        for j in range(k+1,r):
            z = tuple(x//3**exp for x in a[k][j])
            for rows in (a,right):
                for row in rows:
                    row[j] = diff(row[j],mul(z,row[k],t),q)
    precision = t - max(exponents)
    sol = [tuple(x//3**v for x in b) for v,b in zip(exponents,rhs)]
    out = []
    for row in right:
        x = ZERO
        for u,v in zip(row,sol):
            x = add(x,mul(u,v,precision),3**precision)
        out.append(x)
    out.append(ONE)
    for j in range(r):
        error = ZERO
        for i, c in enumerate(out):
            error = add(error,mul(c,s[i+j],precision),3**precision)
        assert error == ZERO
    return out, precision, exponents


def extract_tags(c, precision, target, work):
    q = 3**precision
    tags = []
    clusters = base_roots(c)
    for seed, size in clusters:
        assert 1 <= size <= 3 and precision - size >= target - 1
        shifted = []
        for k in range(len(c)):
            value = ZERO
            for j in range(k,len(c)):
                term = mul(c[j], power(seed,j-k,precision),precision)
                value = add(value,scale(term,comb(j,k)*3**k,q),q)
            assert all(x % 3**size == 0 for x in value)
            shifted.append(tuple(x//3**size for x in value))
        digits = base_roots(shifted)
        assert len(digits) == size and all(m == 1 for _,m in digits)
        for d, _ in digits:
            y = lift_simple(shifted,d,target-1,work)
            z = add(seed,scale(y,3,3**target),3**target)
            assert not any(poly_value(c,z,target))
            tags.append(z)
    return tags, [m for _,m in clusters]


def recover(tags,t,grade,work):
    out = set()
    for tag in tags:
        coeffs = [scale(tag,-1,3**t)] + [ZERO]*(2*N-1)+[ONE]
        seeds = base_roots(coeffs)
        assert len(seeds) == 2*N and all(m == 1 for _,m in seeds)
        for root,_ in seeds:
            value = lift_simple(coeffs,root,t,work)
            word = place(t).decode(value)
            work["orthogonal coefficient decodes"] += 1
            check = sum(v*pow(OMEGA,i,P) for i,v in enumerate(word)) % P
            if not check and norm(word)==grade:
                out.add(word)
    return out


def main():
    cap = min(norm(v) for v in reduce_rows(native_basis(N,P,OMEGA),.99))
    work = Counter()
    counts = []
    for e in range(1,cap+1):
        counts.append(grade_count(e,work))
        if counts[-1]:
            break
    assert counts[-1] and counts[-1] % (2*N) == 0
    grade = len(counts)
    r = counts[-1]//(2*N)
    t = 2
    while 3**t <= 4*grade:
        t += 1
    T = t + 10
    s = joined_moments(grade,r,T,work)
    assert s[0] == scale(ONE,r,3**T)
    c, precision, smith = recurrence(s,T)
    assert max(smith)<=4
    tags, clusters = extract_tags(c,precision,t,work)
    words = recover(tags,t,grade,work)
    assert len(words)==counts[-1]

    full_reference = set()
    audit_size = 0
    for e in range(1,grade+1):
        budget = shell(N,e)
        audit_size += len(budget)
        hits = {w for w in budget if sum(v*pow(OMEGA,i,P) for i,v in enumerate(w)) % P==0}
        assert len(hits) == counts[e-1]
        full_reference |= hits
    assert full_reference == words
    buckets = Counter(place(1).label(w) for w in words)
    assert max(buckets.values()) == 3
    for u in set(buckets):
        cluster = [w for w in words if place(1).label(w)==u]
        if len(cluster)==3:
            assert all(sum(col)==0 for col in zip(*cluster))
    assert len({place(2).label(w) for w in words}) == len(words)
    actual = [ZERO for _ in s]
    for word in words:
        tag = power(place(T).label(word),2*N,T)
        for j in range(len(s)):
            actual[j] = add(actual[j],power(tag,j,T),3**T)
    assert [scale(v,pow(2*N,-1,3**T),3**T) for v in actual] == s
    print(f"n={N} p={P} omega={OMEGA} basis cap={cap} grade counts={counts}")
    print(f"orbit count={r} moments={len(s)} input precision={T} Smith={smith}"
          f" recurrence precision={precision} target precision={t}")
    print(f"tag cluster sizes mod3={clusters}; distinct tags mod9={len({red(v,9) for v in tags})}")
    print(f"additive mod3 occupancy histogram={dict(Counter(buckets.values()))}"
          f"; distinct additive residues mod9={len(words)}")
    print(f"decoded full words={len(words)}, original oracle examined={audit_size}")
    print("charged moment source and recovery",dict(sorted(work.items())))


if __name__ == "__main__":
    main()
