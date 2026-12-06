"""Exact flag acquisition on the native lattice (n,p,omega)=(4,17,2).

Run python3 experiments/affordable_gram_flags.py. The short dictionary contains
nonbasis rows and multiples. The cap comes from native Gram-LLL. The search
uses the input dictionary and exact restricted strides. All independent flags,
the LP dual and the full native ball are independent small-instance audits.
The LLL incumbent already attains the minimum on this input.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import permutations
import json
from math import gcd, isqrt

from sympy import Matrix, gcdex

from native_full_lane_join import energy, integer_ball, kernel_incumbent


N, P, OMEGA = 4, 17, 2
H = tuple(pow(OMEGA, i, P) for i in range(N))
ROWS = tuple(Matrix([r]) for r in (
    (2,1,0,0), (1,2,0,0), (0,0,2,1), (0,0,1,2),
    (0,0,0,3), (2,0,0,0),
))
LEAF = 1
ROOT_KERNEL = Matrix([[P, -H[1], -H[2], -H[3]],
                      [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
V0 = (2*N-1).bit_length()+2


def restrict(kernel, row):
    """Unimodular integer coefficient change: first step reads d; tail reads 0."""
    readings = row*kernel
    d = gcd(*map(int, readings))
    if not d:
        return None
    change = Matrix.eye(kernel.cols)
    for j in range(1, kernel.cols):
        a, b = (readings*change)[0, 0], (readings*change)[0, j]
        if not b:
            continue
        s, t, g = gcdex(a, b)
        left, right = change[:, 0], change[:, j]
        change[:, 0] = s*left+t*right
        change[:, j] = (-b//g)*left + (a//g)*right
    if (readings*change)[0, 0] < 0:
        change[:, 0] = -change[:, 0]
    assert abs(change.det()) == 1 and list(readings*change) == [d]+[0]*(kernel.cols-1)
    moved = kernel*change
    return d, moved[:, 0], moved[:, 1:]


@dataclass
class Step:
    stride: int
    squared_width: F
    unit_step: Matrix
    next_kernel: Matrix


def step_from(kernel, i):
    r = ROWS[i]
    moves = restrict(kernel,r)
    if moves is None:
        return None
    d, u, tail = moves
    readings = r*kernel
    squared = F((readings*(kernel.T*kernel).inv()*readings.T)[0])/d**2
    return Step(d, squared, u, tail)


@cache
def kernel_of(mask):
    if mask == 0:
        return ROOT_KERNEL
    i = mask.bit_length()-1
    previous = kernel_of(mask ^ (1<<i))
    moves = restrict(previous, ROWS[i])
    return previous if moves is None else moves[2]


@cache
def geometry(mask, i):
    return step_from(kernel_of(mask), i)


def bins(width, cap):
    result = [(F(0), 0)]
    k = 0
    while True:
        cost = F((2**(k+1)-1)**2, 4)/width
        if cost > cap:
            return result
        result.append((cost,V0+2*k))
        k += 1


def losses(widths, cap, audit=False):
    # Each row's successive value/cost slopes decrease, so sorted edges solve
    # the LP; a partial edge is exactly a convex combination of its endpoints.
    curves = [bins(w,cap) for w in widths]
    edges = []
    for curve in curves:
        prior = None
        for (a,b),(c,d) in zip(curve,curve[1:]):
            slope = F(d-b,c-a)
            assert prior is None or slope < prior
            edges.append((slope,c-a))
            prior = slope
    budget, value = F(cap), F(0)
    for slope, extent in sorted(edges,reverse=True):
        take = min(budget,extent)
        value += take*slope
        budget -= take
        if budget == 0:
            break
    if audit:
        # Independent Lagrange dual over its rational breakpoints, including
        # all chord intersections (also ones below the true upper hull).
        breaks = {F(0)}
        for curve in curves:
            for j,(a,b) in enumerate(curve):
                for c,d in curve[j+1:]:
                    breaks.add(F(d-b,c-a))
        dual = min(lam*cap+sum(max(b-lam*a for a,b in curve) for curve in curves)
                   for lam in breaks)
        assert value == dual
    return value


def widths_for(flag):
    mask = 0
    widths = []
    for i in flag:
        step = geometry(mask,i)
        if step is None:
            return None
        widths.append(step.squared_width)
        mask |= 1<<i
    return tuple(widths)


def acquire(cap, budget, stats):
    """Close freely in catalogue order and branch only at a true stall."""
    paid_limit = int(budget//V0)
    threshold = F(budget,V0)
    def search(flag, mask, widths, paid):
        stats["nodes"] += 1
        while len(flag) < N-LEAF:
            choices = []
            for i in range(len(ROWS)):
                row = geometry(mask,i)
                stats["catalogue_tests"] += 1
                if row is None:
                    continue
                if cap*row.squared_width <= threshold:
                    flag += (i,)
                    mask |= 1<<i
                    widths += (row.squared_width,)
                    stats["free_appends"] += 1
                    break
                choices.append((i,row.squared_width))
            else:
                stats["stalls"] += 1
                if paid == paid_limit:
                    return None
                for i,w in choices:
                    stats["paid_branches"] += 1
                    ans = search(flag+(i,), mask | (1<<i), widths+(w,), paid+1)
                    if ans is not None:
                        return ans
                return None
        v = losses(widths,cap)
        stats["prefix_lps"] += 1
        return (flag, paid, v) if v <= 5*budget else None
    return search((),0,(),0)


def state_price(flag,cap):
    outcomes = defaultdict(F)
    completed = Counter()
    stats = Counter()
    def visit(depth, origin, kernel, probability):
        stats["nodes"] += 1
        normal = (kernel.T*kernel).inv()*kernel.T*origin
        minimum = origin-kernel*normal
        real_energy = F(minimum.dot(minimum))
        assert real_energy <= cap
        if depth == len(flag):
            step = kernel[:,0]
            vertex = -F(origin.dot(step),step.dot(step))
            lo = vertex.numerator//vertex.denominator
            candidates = [origin+k*step for k in range(lo-1,lo+3)]
            word = min((x for x in candidates if any(x)),
                       key=lambda x: (x.dot(x),tuple(x)))
            e = int(word.dot(word))
            assert sum(h*int(a) for h,a in zip(H,word)) % P == 0
            outcomes[e] += probability
            completed[tuple(word)] += 1
            stats["affine_leaves"] += 1
            return
        i = flag[depth]
        next_step = step_from(kernel,i)
        offset = F((ROWS[i]*(origin-minimum))[0])/next_step.stride
        radius_squared = (cap-real_energy)*next_step.squared_width
        # This enlarged integer interval has at most three extra endpoints.
        radius = isqrt(radius_squared.numerator//radius_squared.denominator)+1
        mid = (-offset.numerator)//offset.denominator
        ks = [k for k in range(mid-radius,mid+radius+2) if (offset+k)**2 <= radius_squared]
        if not ks:
            stats["empty"] += 1
            outcomes["empty"] += probability
            return
        best = min(ks,key=lambda k: (abs(k+offset),k))
        tail = {k:F(1,abs(k-best)*(abs(k-best)+1)) for k in ks if k != best}
        prob = {k:w/(N*sum(tail.values())) for k,w in tail.items()}
        prob[best] = F(N-1,N) if tail else F(1)
        assert sum(prob.values()) == 1
        for k, weight in prob.items():
            visit(depth+1, origin+k*next_step.unit_step, next_step.next_kernel, probability*weight)
    visit(0,Matrix.zeros(N,1),ROOT_KERNEL,F(1))
    assert sum(outcomes.values()) == 1
    return outcomes, completed, stats


def saturated_pair_check(cap):
    # These two catalogue rows span vectors of the form (a,2a,b,2b).
    # In the native dual their coefficients are A/p and B/p, B=4A mod p.
    left, right = ROWS[1], ROWS[3]
    assert Matrix([H]) == left + 4*right
    coefficient_basis = Matrix([[1, 4], [0, P]])
    reduced = coefficient_basis.lll()
    num = reduced.row(0)
    assert num.dot(num) == P and (num[1] - 4*num[0]) % P == 0
    # A^2+B^2 is 0 mod p, so the attained positive numerator P is minimal.
    assert (1 + 4**2) % P == 0
    physical = (num[0]*left + num[1]*right)/P
    assert all(x.is_Integer for x in physical*ROOT_KERNEL)
    singles = [geometry(0,i).squared_width * cap for i in (1,3)]
    mixed = F(physical.dot(physical)) * cap
    assert mixed <= 2 < min(singles)
    return {"individual_scaled_widths": [str(x) for x in singles],
            "saturated_scaled_width": str(mixed), "free_threshold": 2}


def replay():
    assert pow(OMEGA,N,P) == P-1 and abs(ROOT_KERNEL.det()) == P
    incumbent = kernel_incumbent(P,H)
    cap = energy(incumbent)
    budget = V0
    trials = []
    while True:
        stats = Counter()
        ans = acquire(cap,budget,stats)
        trials.append({"budget":budget, **stats})
        if ans:
            break
        budget *= 2
    flag, paid, value = ans
    # All inputs to the state (in particular the flag) are now fixed.
    prices, completions, price_work = state_price(flag,cap)
    all_prices = {}
    for order in permutations(range(len(ROWS)),N-LEAF):
        widths = widths_for(order)
        if widths is not None:
            all_prices[order] = losses(widths,cap,audit=True)
    monotone_checks = 0
    for mask in range(1 << len(ROWS)):
        if kernel_of(mask).cols < 2:
            continue
        for j in range(len(ROWS)):
            if geometry(mask, j) is None:
                continue
            child_mask = mask | (1 << j)
            for i in range(len(ROWS)):
                after = geometry(child_mask, i)
                if after is None:
                    continue
                before = geometry(mask, i)
                assert after.stride % before.stride == 0
                assert after.squared_width <= before.squared_width
                monotone_checks += 1
    by_grade = Counter()
    visits = 0
    for word in integer_ball(N,cap):
        visits += 1
        if any(word) and sum(h*x for h,x in zip(H,word)) % P == 0:
            by_grade[energy(word)] += 1
    mu = min(by_grade)
    assert all_prices[flag] == value
    assert 0 < prices[mu] <= 1 and int(mu)==5 and paid>0
    selected = []
    mask = 0
    for i in flag:
        step = geometry(mask,i)
        selected.append({"row":i, "stride":int(step.stride), "squared_width":str(step.squared_width)})
        mask |= 1<<i
    # Demonstrate true projected stride and a nonprimitive catalogue row.
    assert geometry(1<<0,1).stride == 3 and geometry(0,5).stride == 2
    assert max(all_prices.values()) > min(all_prices.values())
    return {
        "input": [N,P,OMEGA], "lll_incumbent":incumbent, "cap_from_lll":cap, "catalogue":[list(map(int,row)) for row in ROWS],
        "leaf_dimension":LEAF, "acquisition":trials, "selected":selected,
        "saturated_pair":saturated_pair_check(cap),
        "paid_steps_on_selected_flag":paid, "selected_lp":str(value),
        "reference_independent_flags":len(all_prices), "min_lp":str(min(all_prices.values())),
        "max_lp":str(max(all_prices.values())), "count_at_best_lp":sum(v==min(all_prices.values()) for v in all_prices.values()),
        "all_flags_dually_checked":True, "one_step_width_and_stride_checks":monotone_checks, "state_counts": dict(price_work),
        "distinct_completions":len(completions), "prepared_probability_by_energy_or_empty":
            {str(e):str(v) for e,v in prices.items()},
        "native_physical_audit": {"ball_points":visits, "minimum":mu, "minimum_multiplicity":by_grade[mu],
                                  "prepared_minimum_probability":str(prices[mu])},
    }


if __name__ == "__main__":
    print(json.dumps(replay(),indent=2))
