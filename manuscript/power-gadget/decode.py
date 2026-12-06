"""Exact affine CVP and ordinary SVP for a base-b power gadget, in standard Python.

The lattice condition is sum(b**i * x[i]) == syndrome (mod q). A rational
target selects CVP, including at target zero. Omitting the target selects SVP.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, lcm
from operator import index


@dataclass(frozen=True)
class DecodeResult:
    witness: tuple
    squared_distance: Fraction
    ties: int
    slices: int
    transitions: int


def _ceil_ratio(x, y):
    return -((-x) // y)


def _one_dimension(q, syndrome, target, svp):
    if svp:
        return DecodeResult((-q,), Fraction(q*q), 2, 2, 0)
    lower = syndrome + q*((target-syndrome)//q)
    candidates = (lower, lower+q)
    costs = [(x-target)**2 for x in candidates]
    least = min(costs)
    return DecodeResult((candidates[costs.index(least)],), least, costs.count(least), 2, 0)


def _price_slice(b, m, weights, norm, nums, den, dot):
    """Price an ordinary closest point on the integer hyperplane g*x=m."""
    # The projection y=t+(m-g*t)g/norm has numerator vector y_num
    # over den*norm. Solve E*c=y-m*e0 from the last row backwards.
    offset = den*m - dot
    y_num = [norm*t + offset*g for t, g in zip(nums, weights)]
    scale = den*norm
    centers = [0]*(len(nums)-1)
    next_center = 0
    for i in range(len(nums)-1, 0, -1):
        next_center = b*next_center - y_num[i]
        centers[i-1] = next_center
    assert b*centers[0] == y_num[0] - m*scale

    # Single-coordinate optimality in the tridiagonal Gram matrix gives
    # |z_i-c_i| <= (b^2+1)/(2(b-1)^2). Every minimizing path is retained.
    radius_num = b*b + 1
    radius_den = 2*(b-1)**2
    grid = scale*radius_den
    rows = []
    for c in centers:
        lo = _ceil_ratio(radius_den*c - radius_num*scale, grid)
        hi = (radius_den*c + radius_num*scale) // grid
        rows.append(range(lo, hi+1))

    previous = rows[0]
    costs = [(den*(m+b*z) - nums[0])**2 for z in previous]
    counts = [1]*len(costs)
    work = len(costs)
    history = []
    for i in range(1, len(rows)):
        current = rows[i]
        next_costs, next_counts, parents = [], [], []
        for z in current:
            base = den*b*z - nums[i]
            least, ties, parent = None, 0, 0
            for j, y in enumerate(previous):
                score = costs[j] + (base - den*y)**2
                if least is None or score < least:
                    least, ties, parent = score, counts[j], j
                elif score == least:
                    ties += counts[j]
            next_costs.append(least)
            next_counts.append(ties)
            parents.append(parent)
        work += len(previous)*len(current)
        costs, counts, previous = next_costs, next_counts, current
        history.append(parents)

    finals = [cost + (-den*z - nums[-1])**2 for z, cost in zip(previous, costs)]
    work += len(finals)
    optimum = min(finals)
    ties = sum(count for score, count in zip(finals, counts) if score == optimum)
    digit = finals.index(optimum)
    z = [0]*len(rows)
    for i in range(len(rows)-1, -1, -1):
        z[i] = rows[i][digit]
        if i:
            digit = history[i-1][digit]
    word = (m + b*z[0], *(b*z[i]-z[i-1] for i in range(1, len(z))), -z[-1])
    return word, optimum, ties, work


def decode(n, b, q, target=None, syndrome=0):
    """Return one witness, exact squared distance, tie count and work counters.

    n >= 1, b >= 2 and q >= 2 are integers. For CVP pass n exact rational
    target coordinates and any integer syndrome. For SVP omit the target
    and use a syndrome divisible by q. The algorithm accepts any gadget
    length. Its slice count can grow when q is small relative to b**n.

    'slices' counts priced integer hyperplanes, including the analytic
    zero layer in SVP. 'transitions' counts first-site, internal and terminal
    path edges priced, excluding hyperplanes handled analytically.
    """
    n, b, q, syndrome = map(index, (n, b, q, syndrome))
    if n < 1 or b < 2 or q < 2:
        raise ValueError("expected n >= 1, b >= 2 and q >= 2")
    syndrome %= q
    svp = target is None
    if svp:
        if syndrome:
            raise ValueError("SVP requires zero syndrome modulo q")
        target = [Fraction(0)]*n
    else:
        target = tuple(target)
        if len(target) != n or any(isinstance(t, float) for t in target):
            raise ValueError("supply n exact rational target coordinates")
        target = [Fraction(t) for t in target]
    if n == 1:
        return _one_dimension(q, syndrome, target[0], svp)

    den = lcm(*(t.denominator for t in target))
    nums = [int(t*den) for t in target]
    weights = [1]
    for _ in range(1,n):
        weights.append(weights[-1]*b)
    norm = sum(g*g for g in weights)
    dot = sum(g*t for g,t in zip(weights, nums))
    period = den*q
    lower, remainder = divmod(dot - den*syndrome, period)
    nearest = lower + int(2*remainder > period)
    if svp:
        # In the zero slice ||Ez||² = (b-1)² ||z||² +
        # b sum_i (z_i-z_(i-1))² with a zero at each boundary. Every
        # nonzero path has at least two nonzero differences. Equality in
        # the minimum b²+1 requires z=+/-e_i.
        best_word = (b, -1) + (0,)*(n-2)
        best, ties, work = b*b+1, 2*(n-1), 0
    else:
        m = syndrome + q*nearest
        best_word, best, ties, work = _price_slice(b,m,weights,norm,nums,den,dot)
    slices = 1

    # The perpendicular squared cost is (den*m-dot)^2/(den^2*norm).
    # Visit both sides in increasing distance, keeping equality for ties.
    radius = isqrt(norm*best)
    low = _ceil_ratio(dot-radius-den*syndrome, period)
    high = (dot+radius-den*syndrome) // period
    left, right = nearest-1, nearest+1
    while low <= left or right <= high:
        if low <= left and (right > high or
                            dot-den*syndrome-period*left <= den*syndrome+period*right-dot):
            layer = left
            left -= 1
        else:
            layer = right
            right += 1
        m = syndrome + q*layer
        if (den*m-dot)**2 > norm*best:
            break
        word, score, count, edges = _price_slice(b,m,weights,norm,nums,den,dot)
        slices += 1
        work += edges
        if score < best:
            best_word, best, ties = word, score, 0
        if score == best:
            ties += count
    assert sum(g*x for g,x in zip(weights, best_word)) % q == syndrome
    assert not svp or any(best_word)
    assert sum((den*x-u)**2 for x,u in zip(best_word, nums)) == best
    return DecodeResult(best_word, Fraction(best,den*den), ties, slices, work)
