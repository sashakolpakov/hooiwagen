"""Exact checks for the prose primitive-decoder investigation.

The signed-prefix Gram family has exponential Voronoi complexity but admits
an implicit closest-point dynamic program. The independent comparator is
shifted rational LDL enumeration. This does not solve general cyclotomic SVP.
"""
from fractions import Fraction
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import json
import random

from exact_svp import ldl


def gram(n):
    assert n >= 4 and n & (n - 1) == 0
    c = 2*n+1
    return tuple(tuple(c if i == j else -1 if abs(i-j) < n//2
                       else 1 if abs(i-j) > n//2 else 0
                       for j in range(n)) for i in range(n))


def energy(g, x):
    return sum(x[i]*x[j]*g[i][j] for i in range(len(g)) for j in range(len(g)))


def closest_dp(g, target):
    n, m, c = len(g), len(g)//2, g[0][0]
    base = [(x+Fraction(1, 2)).numerator//(x+Fraction(1, 2)).denominator for x in target]
    base[0] -= sum(base) % 2
    residual = tuple(x-z for x, z in zip(target, base))
    assert abs(residual[0]) <= Fraction(3, 2)
    assert all(abs(x) <= Fraction(1, 2) for x in residual[1:])
    bound = energy(g, residual)
    radius_squared = bound/Fraction(n+3)
    radius = isqrt((radius_squared.numerator+radius_squared.denominator-1)//radius_squared.denominator)+1
    choices = []
    for x in residual:
        lo = -((radius-x).numerator//(radius-x).denominator)
        hi = (radius+x).numerator//(radius+x).denominator
        assert -n-3 <= lo <= hi <= n+3
        choices.append(range(lo, hi+1))
    a = tuple(sum(g[i][j]*residual[j] for j in range(n)) for i in range(n))
    scale = lcm(*(x.denominator for x in a))
    ai = tuple(int(scale*x) for x in a)
    values, traces, transitions, largest = {(0, 0): 0}, [], 0, 1
    for i in range(m):
        following, trace = {}, {}
        local = [(u, v, scale*(c+1)*(u*u+v*v)-2*(ai[i]*u+ai[m+i]*v))
                 for u in choices[i] for v in choices[m+i]]
        for (U, V), value in values.items():
            for u, v, extra in local:
                state = (U+u, V+v)
                cost = value+extra+2*scale*(U*v-V*u)
                transitions += 1
                if state not in following or cost < following[state]:
                    following[state] = cost
                    trace[state] = ((U, V), u, v)
        traces.append(trace)
        values = following
        largest = max(largest, len(values))
    best, state = min((value-scale*(U*U+V*V), (U, V))
                      for (U, V), value in values.items() if (U+V) % 2 == 0)
    x = [0]*n
    for i in reversed(range(m)):
        state, x[i], x[m+i] = traces[i][state]
    assert state == (0, 0) and sum(x) % 2 == 0
    distance = energy(g, tuple(Fraction(z)-r for z, r in zip(x, residual)))
    assert distance == Fraction(best, scale)+bound <= bound
    answer = tuple(z+b for z, b in zip(x, base))
    assert sum(answer) % 2 == 0
    return answer, distance, {"transitions": transitions, "largest_state_table": largest}


def closest_enumeration(g, target, node_limit=500000):
    lower, diagonal = ldl(g)
    n, nodes, x = len(g), 0, [0]*len(g)
    answer, best = (0,)*n, energy(g, target)

    def visit(i, used):
        nonlocal answer, best, nodes
        nodes += 1
        assert nodes <= node_limit
        if i < 0:
            if sum(x) % 2 == 0 and used < best:
                answer, best = tuple(x), used
            return
        center = sum(lower[j][i]*(x[j]-target[j]) for j in range(i+1, n))-target[i]
        r2 = (best-used)/diagonal[i]
        if r2 < 0:
            return
        den, num = center.denominator, center.numerator
        radius = isqrt((r2.numerator*den*den)//r2.denominator)
        lo, hi = -((radius+num)//den), (radius-num)//den
        for z in range(lo, hi+1):
            x[i] = z
            cost = used+diagonal[i]*(Fraction(z)+center)**2
            if cost <= best:
                visit(i-1, cost)
        x[i] = 0

    visit(n-1, Fraction(0))
    assert best == energy(g, tuple(Fraction(z)-t for z, t in zip(answer, target)))
    return answer, best, nodes


def main():
    facets, cases = [], []
    rng = random.Random(20261130)
    for n in (4, 8, 16):
        g, m, c = gram(n), n//2, 2*n+1
        assert all(sum(abs(g[i][j]) for j in range(n) if i != j) == n-2 for i in range(n))
        assert all((-1 if i == n-1 else 1)*(-1 if j == n-1 else 1)*g[(i+1) % n][(j+1) % n]
                   == g[i][j] for i in range(n) for j in range(n))
        minima = {}
        for half in product((-1, 0, 1), repeat=m):
            mask = sum(1 << i for i, z in enumerate(half) if z)
            if not mask:
                continue
            q = energy(g, half+(0,)*m)
            if mask not in minima or q < minima[mask][0]:
                minima[mask] = (q, 1)
            elif q == minima[mask][0]:
                minima[mask] = (q, minima[mask][1]+1)
        assert len(minima) == 2**m-1
        assert all(q == k*(c-k+1) and count == 2
                   for mask, (q, count) in minima.items() for k in (mask.bit_count(),))
        even = sum(mask.bit_count() % 2 == 0 for mask in minima)
        assert even == 2**(m-1)-1
        facets.append({"degree": n, "parity_classes_checked": len(minima),
                       "kernel_facet_pairs_certified": even})
        for bits in (0, 160):
            target = tuple(Fraction(rng.randrange(-5, 6), 8)+((1 << bits)*(i % 3-1) if bits else 0)
                           for i in range(n))
            dp, distance, stats = closest_dp(g, target)
            # Translate the independent enumeration by the DP output, which is
            # already verified to be in K. This controls magnitude, not energy.
            residual = tuple(t-z for t, z in zip(target, dp))
            _, independent, nodes = closest_enumeration(g, residual)
            assert independent == distance
            cases.append({"degree": n, "large_integer_target_bits": bits,
                          "closest_squared_distance": str(distance),
                          "independent_LDL_nodes": nodes, **stats})
            print(json.dumps(cases[-1]), flush=True)
    result = {"facet_checks": facets, "closest_point_checks": cases,
              "all_comparisons_use_exact_arithmetic": True,
              "uses_Voronoi_or_shortest_vector_oracle": False,
              "general_invariant_metric_solver_implemented": False,
              "universal_quasipolynomial_quantum_SVP_proved": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
