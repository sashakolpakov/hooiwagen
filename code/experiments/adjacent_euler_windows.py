"""Verify disjoint adjacent-scale windows and exact Euler ranks on a native split.

Grade lists and products are explicit small-instance references. The rank
comparison counts occupied residue eigenspaces; it does not time a Wronskian
solver or assume that its rank stays small at larger dimension.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt


P, OMEGA, N = 257, 2, 8


def ceildiv(a, b):
    return -((-a)//b)


def nearest(a, denominator):
    # Nearest integer, ties toward +infinity, also on negative inputs.
    return (2*a+denominator)//(2*denominator)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def center(a):
    return (a+P//2) % P-P//2


@lru_cache(None)
def words(dimension, grade):
    radius = isqrt(grade)
    return [w for w in product(range(-radius,radius+1), repeat=dimension)
            if dot(w,w) == grade]


def allowed_values(lo, hi, k, e, budget, vmax):
    """For a fixed adjacent discrepancy e, enumerate candidate z_(k+1)."""
    if k == 0:
        left, right = ceildiv(lo-e, 2), (hi-e)//2
    else:
        h = 2**k
        left = ceildiv(ceildiv(lo,h)+budget-e, 2)
        right = (hi//h-budget-e)//2
    left, right = max(left,-vmax), min(right,vmax)
    step = 2**(k+1)
    low_end = min(right, ceildiv(lo,step)+budget-1)
    high_start = max(left, hi//step-budget+1)
    # Merge the lower and upper failures to count their overlap only once.
    return (*range(left, low_end+1), *range(max(low_end+1,high_start), right+1))


def raw_lifts(lo, hi, bound):
    return [(lo+j*P,hi+j*P)
            for j in range(ceildiv(-bound-hi,P), (bound-lo)//P+1)]


def cell_data(left, original, window_weights, grade, lo, hi, budget, stats):
    bound = isqrt(grade*dot(window_weights,window_weights))
    raw_intervals = raw_lifts(lo,hi,bound)
    # I_(k+1) cannot fit once its full width already exceeds the interval.
    last = 0
    while 2**(last+2)*budget <= hi-lo:
        last += 1
    cells, active = {}, set()
    for k in range(last+1):
        a = [nearest(x,2**k) for x in window_weights]
        b = [nearest(x,2**(k+1)) for x in window_weights]
        discrepancy = [u-2*v for u,v in zip(a,b)]
        assert max(map(abs,discrepancy)) <= 1
        vmax = isqrt(grade*dot(b,b))
        parts = defaultdict(list)
        for w in left:
            parts[dot(discrepancy,w)].append((w,dot(original,w),dot(b,w)))
        for e in range(-budget,budget+1):
            for l,u in raw_intervals:
                for v in allowed_values(l,u,k,e,budget,vmax):
                    stats["input menu tuples"] += 1
                    assert (k,e,v) not in cells
                    cells[k,e,v] = parts[e]
                    if parts[e]:
                        active.add((k,e))
    memberships = Counter()
    for (_,_,v),part in cells.items():
        for w,_,z in part:
            if z == v:
                memberships[w] += 1
    assert all(memberships[w] == int(lo <= dot(window_weights,w) % P <= hi) for w in left)
    stats["left-word partition checks"] += len(left)
    stats["nonempty-grade (k,e) groups"] += len(active)
    return cells


def eigensupport(monomials):
    # Different raw monomials in one residue eigenspace have distinct powers
    # of X^p,Y^p, so they cannot cancel each other as rational functions.
    return {(x % P,y % P) for (x,y),weight in monomials.items() if weight % P}


def price(left, right, a, left_grade, lo, hi, budget, stats):
    left_weights, right_weights = a
    window_weights = tuple(center(3*t) for t in left_weights)
    right_keys = [dot(right_weights,w) for w in right]
    right_count = Counter(v % P for v in right_keys)
    exact = sum(right_count[-dot(left_weights,w) % P] for w in left
                if lo <= dot(window_weights,w) % P <= hi)
    # Audit the exact foreign rank of the geometric slack polynomial.
    slack = Counter((dot(left_weights,w)+r, dot(window_weights,w)+j)
                    for w in left for r in right_keys for j in range(hi-lo+1))
    support = eigensupport(slack)
    slack_rank = len(support)-int((0,hi) in support)
    cells = cell_data(left,left_weights,window_weights,left_grade,lo,hi,budget,stats)
    cache, ranks = {}, []
    excluded_aliases = obtained = 0
    for (k,e,v),part in cells.items():
        if not part:
            continue
        if (k,e) not in cache:
            no_slack = Counter((u+r,z) for _,u,z in part for r in right_keys)
            cache[k,e] = eigensupport(no_slack)
        support = cache[k,e]
        ranks.append(len(support)-int((0,v % P) in support))
        # Evaluate the target class and select the requested raw Y coefficient.
        # On this finite replay we use an explicit opposite-residue dictionary.
        for _,u,z in part:
            if z % P == v % P:
                if z == v:
                    obtained += right_count[-u % P]
                else:
                    excluded_aliases += right_count[-u % P]
    assert obtained == exact
    stats["alias pairs excluded by exact Y coefficient"] += excluded_aliases
    stats["priced window grades"] += 1
    return exact, slack_rank, max(ranks,default=0)


def main():
    assert pow(OMEGA,N,P)==P-1
    weights = tuple(tuple(center(pow(OMEGA,i,P)) for i in range(j,N,2)) for j in (0,1))
    windows = ((0,128),(129,256))
    counts, total = Counter(), Counter()
    audit = []
    for grade in range(1,9):
        for le in range(grade+1):
            left, right = words(N//2,le), words(N//2,grade-le)
            if not left or not right:
                continue
            for lo,hi in windows:
                hit,slack,compressed = price(left,right,weights,le,lo,hi,grade,counts)
                total[grade] += hit
                audit.append((slack,compressed,hit,le,grade-le,lo,hi))
        if total[grade]:
            break
    print("p, omega, degrees",P,OMEGA,N,"shell counts",sorted(total.items()))
    print("wide windows",windows,"max original rank",max(x[0] for x in audit),
          "max single no-slack rank",max(x[1] for x in audit))
    for row in audit:
        if row[2]:
            print("occupied (slack rank, worst cell rank, words, left/right energy, window)",row)
    print("largest empty original rank and corresponding cell rank",max(row for row in audit if not row[2]))
    print("work",dict(counts))
    assert grade==5 and total[grade]==16
    assert max(x[0] for x in audit) > 50*max(x[1] for x in audit)


if __name__ == "__main__":
    main()
