"""Integral directional moments and an archimedean field-form certificate.

The constructor uses balanced integral feature transfers, Hermite normal forms,
and a bounded search in the coefficient dual. The direct physical pair table is
used only as an independent audit of one small branch.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, isqrt, lcm

from flint import fmpq_mat, fmpz_mat

from integral_score_join import hnf
from relative_target_forms import half_shell, line_words, multiply, powers, rooted_directions


def unpack(row, m):
    return [row[j:j+m] for j in range(0, len(row), m)]


def flatten(blocks):
    return tuple(x for block in blocks for x in block)


def conjugate(a):
    return (a[0],) + tuple(-v for v in a[:0:-1])


def rotate(a):
    return (-a[-1],) + tuple(a[:-1])


def field_norm(a):
    m = len(a)
    columns = [a]
    for _ in range(1, m):
        columns.append(rotate(columns[-1]))
    return int(fmpz_mat(columns).det())


def feature(y, a, d):
    vals = flatten(powers(a, d))
    return vals + tuple(y*z for z in vals)


def add_features(u, v, m, d):
    a, b = unpack(u, m), unpack(v, m)
    k = d + 1
    ordinary = []
    marked = []
    for h in range(k):
        value, score_value = [0]*m, [0]*m
        for j in range(h + 1):
            factor = comb(h, j)
            monomial = multiply(a[j], b[h-j])
            left = multiply(a[k+j], b[h-j])
            right = multiply(a[j], b[k+h-j])
            for t in range(m):
                value[t] += factor * monomial[t]
                score_value[t] += factor * (left[t] + right[t])
        ordinary.append(value)
        marked.append(score_value)
    return flatten(ordinary + marked)


@dataclass(frozen=True)
class Cell:
    rows: tuple
    low: int
    high: int


def compile_side(weights, sites, budget, period, degree):
    m = len(weights)
    if len(sites) == 1:
        i = sites[0]
        leaves = {}
        for digit in range(-isqrt(budget), isqrt(budget)+1):
            a = tuple(digit if j == i else 0 for j in range(m))
            y = digit * weights[i]
            leaves.setdefault((digit**2, y % period), []).append((y, feature(y, a, degree)))
        return {key: Cell(hnf([r for _, r in group]), min(y for y, _ in group),
                          max(y for y, _ in group)) for key, group in leaves.items()}

    left = compile_side(weights, sites[::2], budget, period, degree)
    right = compile_side(weights, sites[1::2], budget, period, degree)
    rows, bounds = {}, {}
    for (e, s), a in left.items():
        for (f, z), b in right.items():
            if e + f > budget:
                continue
            key = (e+f, (s+z) % period)
            rows.setdefault(key, []).extend(add_features(u, v, m, degree)
                                            for u, v in product(a.rows, b.rows))
            low, high = a.low+b.low, a.high+b.high
            if key in bounds:
                low, high = min(low, bounds[key][0]), max(high, bounds[key][1])
            bounds[key] = (low, high)
    return {key: Cell(hnf(group), *bounds[key]) for key, group in rows.items()}


def residual_payload(u, v, target, m, d):
    a, b = unpack(u, m), unpack(v, m)
    residual, homogeneous = [], []
    k = d+1
    for h in range(k):
        for j in range(h+1):
            monomial = multiply(a[j], b[h-j])
            left = multiply(a[k+j], b[h-j])
            right = multiply(a[j], b[k+h-j])
            residual.extend(l+r-target*z for l, r, z in zip(left, right, monomial))
            if h == d:
                homogeneous.extend(monomial)
    return tuple(residual + homogeneous)


def integral_payload(left, right, target, m, d):
    joint = hnf([residual_payload(x, y, target, m, d) for x, y in product(left.rows, right.rows)])
    width = m*(d+1)
    residual = fmpz_mat([r[:-width] for r in joint])
    image, transformation = residual.hnf(transform=True)
    dependencies = [t for t, r in zip(transformation.tolist(), image.tolist()) if not any(r)]
    if not dependencies:
        payload = ()
    else:
        payload = hnf((fmpz_mat(dependencies) * fmpz_mat([r[-width:] for r in joint])).tolist())
    # With residual coordinates first, the zero-residual suffix also generates
    # the exact integral image because the preceding HNF rows have distinct pivots.
    assert payload == hnf([r[-width:] for r in joint if not any(r[:-width])])
    return payload


def order_closure(payload, m):
    generators = []
    for row in payload:
        blocks = unpack(row, m)
        for _ in range(m):
            generators.append(flatten(blocks))
            blocks = [rotate(b) for b in blocks]
    return hnf(generators)


def dual_search(closed, m, d, budget):
    """Try all dual LLL rows, then signed two-row sums. Failure is unresolved."""
    size = m*(d+1)
    if not closed:
        return ((1,)+(0,)*(m-1),) + ((0,)*m,)*d, {"branch": "rational", "rank": 0}
    matrix = fmpz_mat(closed)
    rank = len(closed)
    if rank < size:
        null, _ = matrix.nullspace()
        c = [conjugate(a) for a in unpack(tuple(int(null[i, 0]) for i in range(size)), m)]
        return tuple(c), {"branch": "rational", "rank": rank}

    index = abs(int(matrix.det()))
    numerator, denominator = fmpq_mat(matrix).inv().transpose().numer_denom()
    den = int(denominator)
    rows = [tuple(map(int, row)) for row in numerator.lll().tolist()]
    scale = lcm(*(comb(d, j) for j in range(d+1)))
    base = {"branch": "dual", "rank": rank, "index": index,
            "threshold": budget**(m*d*(d+1)//2), "denominator": den}

    def candidates():
        yield from rows
        for a, b in combinations(rows, 2):
            for sign in (-1, 1):
                yield tuple(x+sign*y for x, y in zip(a, b))

    for which, row in enumerate(candidates(), 1):
        c = [conjugate(a) for a in unpack(row, m)]
        if not any(flatten(c)):
            continue
        gram = [0]*m
        for j, block in enumerate(c):
            prod = multiply(block, conjugate(block))
            for i, value in enumerate(prod):
                gram[i] += (scale // comb(d, j))*value
        # Squared upper bound on the absolute norm of the unscaled integral value.
        bound = Fraction(budget**(m*d)*field_norm(tuple(gram)), (scale*den*den)**m)
        assert bound > 0
        if bound < 1:
            # Check integrality directly in field coordinates on every basis row.
            for generator in closed:
                summands = [multiply(x, y) for x, y in zip(c, unpack(generator, m))]
                assert all(sum(t) % den == 0 for t in zip(*summands))
            factor = gcd(*flatten(c))
            form = tuple(tuple(x//factor for x in block) for block in c)
            return form, dict(base, bound=bound, candidate=which)
    return None, base


def direct_payload(left, right, target, m, d):
    """Independent replay oracle on actual pairs, without marginal HNF transfer."""
    rows = []
    for (y, a), (z, b) in product(left, right):
        ap, bp = powers(a, d), powers(b, d)
        terms = [multiply(ap[j], bp[h-j]) for h in range(d+1) for j in range(h+1)]
        rows.append(tuple((y+z-target)*x for x in flatten(terms)) + flatten(terms[-d-1:]))
    width = m*(d+1)
    return hnf([row[-width:] for row in hnf(rows) if not any(row[:-width])])


def audit():
    n, p, omega, period, cap = 8, 17, 3, 3, 3
    m = n//2
    w = tuple((pow(omega, i, p)+p//2) % p-p//2 for i in range(n))
    tables = {
        d: [compile_side(w[k::2], tuple(range(m)), cap, period, d) for k in (0, 1)]
        for d in (1, 2)
    }
    e, f, r, t, d = 1, 2, 1, -17, 2
    lc, rc = tables[d][0][e, r], tables[d][1][f, (t-r) % period]
    raw = integral_payload(lc, rc, t, m, d)
    closed = order_closure(raw, m)
    left = [(sum(h*v for h, v in zip(w[::2], x)), x) for x in half_shell(m, e)]
    right = [(sum(h*v for h, v in zip(w[1::2], x)), x) for x in half_shell(m, f)]
    left = [(s, x) for s, x in left if s % period == r]
    right = [(z, b) for z, b in right if (t-z) % period == r]
    assert lc.rows == hnf([feature(s, x, d) for s, x in left])
    assert rc.rows == hnf([feature(z, b, d) for z, b in right])
    assert raw == direct_payload(left, right, t, m, d)
    form, result = dual_search(closed, m, d, cap)
    assert len(raw) == 8 and result["rank"] == 12
    assert result["index"] == 2**7 * 17**3 == 628864
    assert result["threshold"] == 531441 and result["index"] > result["threshold"]
    assert form is not None and result["bound"] < 1
    roots = rooted_directions(form)
    accepted = line_words(roots, (e, f), t, w, period, r)
    actual = {tuple(v for pair in zip(a, b) for v in pair)
              for (s, a), (z, b) in product(left, right) if s+z == t}
    assert accepted == actual and accepted
    print("full-rank payload", len(raw), result, "form", form,
          "field directions", roots, "physical words", sorted(accepted))

    # Price all reachable grades, carries, splits and residue pairs without
    # prior knowledge of a winning branch. Also compare the rational-only gate.
    found = set()
    unresolved, rational_unresolved = Counter(), Counter()
    for grade in range(1, cap+1):
        for a in range(grade+1):
            b = grade-a
            for lr in range(period):
                left0 = tables[1][0].get((a, lr))
                if left0 is None:
                    continue
                for rr in range(period):
                    right0 = tables[1][1].get((b, rr))
                    if right0 is None:
                        continue
                    lo, hi = left0.low + right0.low, left0.high + right0.high
                    for target in range(lo+(-lo) % p, hi+1, p):
                        if (target-lr) % period != rr:
                            continue
                        supplied = None
                        rational = False
                        for degree in (1, 2):
                            l = tables[degree][0][a, lr]
                            rcell = tables[degree][1][b, rr]
                            module = order_closure(integral_payload(l, rcell, target, m, degree), m)
                            form, stats = dual_search(module, m, degree, grade)
                            if form is not None:
                                if supplied is None:
                                    supplied = form
                                rational |= stats["branch"] == "rational"
                            if rational:
                                break
                        if not rational:
                            rational_unresolved[grade] += 1
                        if supplied is None:
                            unresolved[grade] += 1
                        else:
                            found.update(line_words(rooted_directions(supplied), (a, b), target, w, period, lr))
    from native_coarse_interval import brute_words
    full = {tuple(x) for g in range(1,cap+1) for x in brute_words(n, g, True)
            if sum(c*v for c,v in zip(w,x)) % p == 0}
    assert found <= full and not any(unresolved[g] for g in range(1,cap))
    assert min(sum(v*v for v in x) for x in found) == min(sum(v*v for v in x) for x in full)
    if not any(unresolved.values()):
        assert found == full
    print("positive-grade counts", [sum(sum(v*v for v in x) == g for x in found) for g in range(1,cap+1)],
          "rational unresolved", [rational_unresolved[g] for g in range(1,cap+1)],
          "with integral dual", [unresolved[g] for g in range(1,cap+1)],
          "true domain", len(full))


if __name__ == "__main__":
    audit()
