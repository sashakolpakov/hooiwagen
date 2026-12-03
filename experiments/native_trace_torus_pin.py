"""Pin a multiplicative character using norms in the proper degree-eight subfield.

Run with python-flint: python experiments/native_trace_torus_pin.py
The previously studied native fixture is (16,47809,21588). Its native LLL
basis determines the energy cap. The replay tries all four single odd
positive binomials on each side, all distinct pairs of eligible LLL seeds,
and all root twists. A table of size p implements finite discrete logs.
"""

import json
from collections import Counter, defaultdict
from itertools import product
from math import gcd

from flint import arb, ctx

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_torus_arithmetic import (
    CyclicIntersection, ball, conjugate, direct_ball, lift, logarithms, multiply,
    positive_chart_roots, profile,
)


def lower_norm_catalogue(n, p, omega, cap):
    """Enclose C=N(f)*conj(N(f)) in the real part of Q[X²], for n=16."""
    assert n == 16
    d = n // 2
    r = d // 2
    root = omega**2 % p
    # For the four real places, sqrt(C_i)=|f(z)f(-z)|. AM-GM gives
    # sum sqrt(C_i) <= 4B, whence the constant term mean(C_i) <= 4B².
    # Every nonconstant cosine coefficient has smaller absolute value.
    limit = r * cap**2
    weights = [(pow(root, j, p) + pow(root, -j, p)) % p for j in range(1, r)]
    counts = Counter()
    buckets = defaultdict(list)
    for a in range(1, limit + 1):
        for b in range(1-a, a):
            buckets[(a + weights[0]*b) % p].append((a, b))
            counts["left_tuples"] += 1
    # The norm vanishes at the known root omega². The other real places
    # pass a certified necessary positivity and sum-of-square-roots test.
    retained = []
    with ctx.workprec(128):
        cosines = [[2*(arb.pi()*t*j/d).cos() for j in range(1, r)] for t in range(1, d, 2)]
        for c, e in product(range(1-limit, limit), repeat=2):
            counts["right_tuples"] += 1
            key = (-weights[1]*c - weights[2]*e) % p
            for a, b in buckets.get(key, ()):
                counts["residue_matches"] += 1
                if max(abs(c), abs(e)) >= a:
                    continue
                counts["bounded_matches"] += 1
                values = []
                for row in cosines:
                    value = a + sum(t*v for t, v in zip(row, (b, c, e)))
                    if value < 0:
                        break
                    if not value > 0:
                        raise ArithmeticError("indeterminate positivity at current precision")
                    values.append(value)
                else:
                    counts["positive"] += 1
                    if not sum(x.sqrt() for x in values) > r * cap:
                        retained.append((a, b, c, e))
    return retained, dict(counts)


def partial_values(coefficients, roots, p):
    return tuple((coefficients[0] + sum(
        c*(pow(z, 2*j, p) + pow(z, -2*j, p))
        for j, c in enumerate(coefficients[1:], 1)
    )) % p for z in roots)


def character(signature, order):
    # Roots indexed 0 and 2 are opposites, as are 1 and 3.
    # For v=(1,v1,v2,v3), this is log ((v0*v2)/(v1*v3))².
    return 2*(signature[1] - signature[0] - signature[2]) % order


def root_twists(rows, plus, minus, logs, p):
    for i, row in enumerate(rows):
        up = [evaluate(row, z, p) for z in plus]
        down = [evaluate(row, z, p) for z in minus]
        if not all(up+down):
            continue
        for h in range(2*len(row)):
            w = [logs[pow(z, h, p)*u*pow(v, -1, p) % p] for z, u, v in zip(plus, up, down)]
            yield i, h, w


def inverse_quartic(log_values, plus, exp, digits, p):
    values = [exp[z % (p-1)] for z in log_values]
    m = len(plus)
    folded = [(sum(v*pow(r, -j, p) for v, r in zip(values, plus)) * pow(m, -1, p)) % p
              for j in range(m)]
    if any(x not in digits for x in folded):
        return None
    return tuple(x for column in zip(*(digits[u] for u in folded)) for x in column)


def proper_norm_coefficients(word):
    conjugate_over_lower = tuple((-v if i % 2 else v) for i, v in enumerate(word))
    product_word = multiply(word, conjugate_over_lower)
    assert not any(product_word[1::2])
    relative_norm = product_word[::2]
    real_word = multiply(relative_norm, conjugate(relative_norm))
    return real_word[:len(relative_norm)//2]


def exact_phase(word, anchor, h):
    n = len(word)
    left = multiply(word, conjugate(anchor))
    right = multiply(anchor, conjugate(word))
    twist = tuple((1 if h < n else -1)*int(k == h % n) for k in range(n))
    return left == multiply(twist, right)


def test_pinned_coset(start, group, projections, phase_logs, counts):
    """List nonempty fibers of the character by solving one scalar congruence."""
    order, step, divisor, period, inverse, kernel = group
    shift = phase_logs[0] + phase_logs[2] - phase_logs[1] - phase_logs[3]
    for trace_ratio, values in projections.items():
        counts["character_tests"] += 1
        difference = (trace_ratio + shift - character(start, order)) % order
        if difference % divisor:
            continue
        first = (difference // divisor) * inverse % period
        for j in range(kernel):
            sig = tuple((x + (first+j*period)*v) % order for x, v in zip(start, step))
            assert (character(sig, order) - shift) % order == trace_ratio
            counts["pinned_signatures_with_multiplicity"] += 1
            yield sig, values


def test_scales(sig, values, w, opts, counts):
    plus, exp, digits, p = opts
    order = p-1
    for log_c0, profiles in values.items():
        # C_0 denotes C(r0²), not the constant coefficient. If s=f(r0),
        # C_0=s^4 v2²/(w0*w2); sig[1] is log(v2).
        power = (log_c0 + w[0] + w[2] - 2*sig[1]) % order
        if power % 4:
            continue
        for offset in (0, order//4):
            counts["fourth_root_pairs_tried"] += 1
            # The other two fourth roots simply negate the physical word.
            log_s = power//4 + offset
            word = inverse_quartic([log_s, *(log_s + u for u in sig)], plus, exp, digits, p)
            if word is not None:
                yield word, profiles


def search(n, p, omega):
    rows = reduce_rows(native_basis(n, p, omega), 0.99)
    cap = min(map(energy, rows))-1
    base, logs = logarithms(p)
    order = p-1
    exp = [0]*order
    for u in range(1, p):
        exp[logs[u]] = u
    plus = positive_chart_roots(n, p, omega)
    minus = [pow(r, -1, p) for r in plus]
    assert len(plus) == 4 and all((plus[i]+plus[i+2]) % p == 0 for i in (0, 1))
    lower, joins = lower_norm_catalogue(n, p, omega, cap)
    projections = defaultdict(lambda: defaultdict(set))
    for coefficients in lower:
        c0, c1 = partial_values(coefficients, plus[:2], p)
        if c0 and c1:
            projections[(logs[c0]-logs[c1]) % order][logs[c0]].add(coefficients)

    pivots = list(ball(4, cap))
    nu = pow(plus[0], 4, p)
    digits = {evaluate(word, nu, p):word for word, _ in pivots}
    assert len(digits) == len(pivots)
    menus = range(1, n//2, 2)
    sides = []
    for roots in (plus, minus):
        side = []
        for j in menus:
            generator = profile([(1+pow(r, j, p)) % p for r in roots], logs, order)
            assert generator is not None
            side.append((j, generator))
        sides.append(side)
    up, down = [[profile([evaluate(row, z, p) for z in roots], logs, order) for row in rows]
                for roots in (plus, minus)]
    twists = list(root_twists(rows, plus, minus, logs, p))
    counts = Counter()
    subgroup_sizes = Counter()
    kernels = Counter()
    pinned_hits = set()
    raw_hits = set()
    raw_cache = {}
    certificate = None
    for j1, left in sides[0]:
        for j2, right in sides[1]:
            cut = CyclicIntersection(left, right, order)
            subgroup_sizes[cut.size] += 1
            small = cut.size <= 8
            if not small:
                step = cut.step
                coefficient = character(step, order)
                divisor = gcd(order, coefficient)
                period = order//divisor
                kernel = cut.size//period
                group = (order, step, divisor, period, pow(coefficient//divisor, -1, period), kernel)
                kernels[cut.size, kernel] += 1
            for i, h, w in twists:
                ow = [(y-w[0]) % order for y in w[1:]]
                for j, d in enumerate(down):
                    if i == j or d is None:
                        continue
                    key = "raw" if small else "pin"
                    counts[key+"_affine_tests"] += 1
                    dest = tuple((a+b) % order for a,b in zip(d,ow))
                    start = cut.witness(up[i], dest)
                    if start is None:
                        continue
                    counts[key+"_nonempty_cosets"] += 1
                    if small:
                        for sig in cut.signatures(start):
                            if sig not in raw_cache:
                                raw_cache[sig] = lift(sig, plus, base, p, omega, cap, digits)
                            raw_hits.update(f for f in raw_cache[sig] if exact_phase(f, rows[i], h))
                        continue
                    for sig, values in test_pinned_coset(start, group, projections, w, counts):
                        for f, forms in test_scales(sig, values, w, (plus, exp, digits, p), counts):
                            if not 0 < energy(f) <= cap or evaluate(f, omega, p):
                                continue
                            c = proper_norm_coefficients(f)
                            if c not in forms or not exact_phase(f, rows[i], h):
                                continue
                            pinned_hits.update([f,tuple(-x for x in f)])
                            if certificate is None:
                                certificate = dict(seeds=[i,j], twist=h, binomial_powers=[j1,j2],
                                                   raw_size=cut.size, step=step,
                                                   character_exponent=coefficient, character_order=period,
                                                   kernel_size=kernel, signature=sig, lower_coefficients=c,
                                                   word=f)
    report = dict(input=[n,p,omega], cap=cap, discrete_log_table=p,
                  lower_work=joins, lower_candidates=len(lower), distinct_pin_ratios=len(projections),
                  distinct_nonzero_value_pairs=sum(len(v) for v in projections.values()),
                  source_phases=len(twists), quartic_pivots=len(pivots), raw_cache_signatures=len(raw_cache),
                  raw_distinct_pivot_trials=len(raw_cache)*(len(pivots)-1), subgroup_sizes=dict(subgroup_sizes),
                  residuals=[dict(original=a, pinned=b, pairs=c) for (a,b),c in sorted(kernels.items())],
                  work=dict(counts), raw_verified=len(raw_hits), pinned_verified=len(pinned_hits),
                  certificate=certificate)
    return report, raw_hits, pinned_hits


if __name__ == "__main__":
    n,p,omega = 16,47809,21588
    report, raw, pinned = search(n,p,omega)
    reference = direct_ball(n,p,omega,report["cap"])
    assert (raw | pinned) <= reference and not raw and pinned
    minimum = min(map(energy,reference))
    assert len(pinned)==8 and len(reference)==32 and all(energy(w)==minimum==8 for w in pinned)
    report.update(independent_minimum=minimum, independent_ball_size=len(reference))
    print(json.dumps(report, indent=2))
