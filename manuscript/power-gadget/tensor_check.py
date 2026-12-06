"""Exact rank-two tensor gadget check. Run with standard Python 3.

The lattice has physical basis (2,0),(1,2) and squared minimum four.
Targets and syndromes below use coordinates in that basis.
"""

from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm


def add(u, v):
    return (u[0]+v[0], u[1]+v[1])


def scale(k, u):
    return (k*u[0], k*u[1])


def physical(u):
    return (2*u[0]+u[1], 2*u[1])


def square(u):
    x, y = physical(u)
    return x*x + y*y


def ceildiv(x, y):
    return -((-x)//y)


def nearest_residue(center, residue, step):
    """One exact nearest lattice point in residue+step*Z^2 in the skew metric."""
    den = lcm(*(F(t).denominator for t in center))
    goal = tuple(int(den*t) for t in center)
    start = tuple(r + step*((t-den*r)//(den*step)) for t,r in zip(goal, residue))
    def cost(x):
        return square(tuple(den*z-t for z,t in zip(x, goal)))
    least, best = cost(start), start
    # G=[[4,2],[2,5]] satisfies G >= I. The scaled coordinate errors are
    # therefore bounded by the physical radius of the known candidate.
    rad = isqrt(least)
    axes = []
    for t,r in zip(goal, residue):
        lo = ceildiv(t-rad-den*r, den*step)
        hi = (t+rad-den*r)//(den*step)
        axes.append(range(r+step*lo, r+step*hi+1, step))
    for x in product(*axes):
        value = cost(x)
        if value < least:
            least, best = value, x
    return best


def slice_decode(b, target, layer, den, numerators):
    """Equality-layer DP with one representative per carry residue modulo 6L."""
    n = len(target)
    weights = [b**i for i in range(n)]
    norm = sum(g*g for g in weights)
    reading = tuple(sum(g*t[j] for g,t in zip(weights,target)) for j in range(2))
    correction = scale(F(1,norm), add(layer, scale(-1,reading)))
    projection = [add(t, scale(g,correction)) for t,g in zip(target,weights)]
    centers = [(0,0)]*(n-1)
    after = (0,0)
    for i in range(n-1,0,-1):
        after = add(scale(b,after), scale(-1,projection[i]))
        centers[i-1] = after
    assert add(layer,scale(b,centers[0])) == projection[0]
    residues = list(product(range(6),repeat=2))
    candidates = [[nearest_residue(c,r,6) for r in residues] for c in centers]
    def local_cost(i, x):
        return square(add(scale(den,x),scale(-1,numerators[i])))
    entries = {}
    parents = []
    for x in candidates[0]:
        entries[x] = (local_cost(0,add(layer,scale(b,x))),1)
    for i in range(1,n-1):
        next_entries, pointers = {}, {}
        for x in candidates[i]:
            options = [(v + local_cost(i,add(scale(b,x),scale(-1,y))), k, y)
                       for y,(v,k) in entries.items()]
            best, _, parent = min(options)
            next_entries[x] = (best,sum(k for v,k,_ in options if v == best))
            pointers[x] = parent
        entries = next_entries
        parents.append(pointers)
    finals = [(v+local_cost(n-1,scale(-1,x)),k,x) for x,(v,k) in entries.items()]
    least, _, last = min(finals)
    carries = [last]
    for pointers in reversed(parents):
        carries.append(pointers[carries[-1]])
    carries.reverse()
    word = [add(layer,scale(b,carries[0]))]
    word.extend(add(scale(b,carries[i]),scale(-1,carries[i-1])) for i in range(1,n-1))
    word.append(scale(-1,carries[-1]))
    assert all(sum(g*x[j] for g,x in zip(weights,word)) == layer[j] for j in range(2))
    assert sum(local_cost(i,x) for i,x in enumerate(word)) == least
    return F(least,den*den), sum(k for v,k,_ in finals if v == least), tuple(word)


def physical_oracle(b, q, target, syndrome, cutoff):
    """Enumerate all physical integer points in the certified Euclidean ball."""
    goals = [physical(t) for t in target]
    den = lcm(*(F(u).denominator for t in goals for u in t))
    nums = [int(den*u) for t in goals for u in t]
    cap = F(cutoff)*den**2
    assert cap.denominator == 1
    best, ties, layers, visited = None, 0, set(), 0

    def visit(i, remaining, coord):
        nonlocal best, ties, layers, visited
        if i == len(nums):
            visited += 1
            word = []
            for j in range(0,len(coord),2):
                x,y = coord[j:j+2]
                if y % 2 or (x-y//2) % 2:
                    return
                word.append(((x-y//2)//2,y//2))
            layer = tuple(sum(b**i*x[j] for i,x in enumerate(word)) for j in range(2))
            if any((u-v) % q for u,v in zip(layer,syndrome)):
                return
            score = cap - remaining
            if best is None or score < best:
                best, ties, layers = score, 0, set()
            if score == best:
                ties += 1
                layers.add(layer)
            return
        radius = isqrt(remaining)
        for x in range(ceildiv(nums[i]-radius,den),(nums[i]+radius)//den+1):
            visit(i+1, remaining-(den*x-nums[i])**2, (*coord,x))

    visit(0,int(cap),())
    assert best is not None
    return F(best,den**2), ties, layers, visited


def check(b, q, target, syndrome, expected=None):
    n = len(target)
    weights = [b**i for i in range(n)]
    norm = sum(g*g for g in weights)
    reading = tuple(sum(g*t[j] for g,t in zip(weights,target)) for j in range(2))
    den = lcm(*(F(u).denominator for t in target for u in t))
    numerators = [tuple(int(den*u) for u in t) for t in target]
    # The word (syndrome,0,...,0) gives this bound without decoding.
    cutoff = square(add(target[0],scale(-1,syndrome))) + sum(square(t) for t in target[1:])
    # The inradius of the physical Voronoi cell is lambda_1/2=1. Any
    # winning layer m has ||m-reading||² <= norm*cutoff. Strictness makes m
    # the unique nearest vector in its own class modulo KqL. This fixture-
    # specific certificate avoids a large universal outer modulus.
    K = 1
    while (K*q)**2 <= norm*cutoff:
        K += 1
    best, ties, winning = None, 0, set()
    for digits in product(range(K),repeat=2):
        residue = add(syndrome,scale(q,digits))
        layer = nearest_residue(reading,residue,K*q)
        cost, count, _ = slice_decode(b,target,layer,den,numerators)
        if best is None or cost < best:
            best, ties, winning = cost, 0, set()
        if cost == best:
            ties += count
            winning.add(layer)
    assert best <= cutoff
    # A physically feasible cost suffices for exhaustive independent
    # verification. Every strictly better or tied point lies in this ball.
    ref, count, planes, visited = physical_oracle(b,q,target,syndrome,best)
    assert (best,ties,winning) == (ref,count,planes)
    if expected:
        assert (best,ties,winning) == expected
    print(f"n={n}, q={q}, s={syndrome}, cost={best}, ties={ties}, "
          f"layers={sorted(winning)}, K={K}, outer_classes={K*K}, "
          f"carry_classes=36, physical_ball_points={visited}")
    return best, ties, winning


if __name__ == "__main__":
    # A midpoint between shortest words in two different equality layers.
    check(2,5,[(F(3,2),-1),(1,0)],(1,-1),(F(5),2,{(1,-1),(6,-1)}))
    # Two closest paths in the same equality layer of a length-three gadget.
    check(2,11,[(2,-1),(F(-1,2),0),(0,0)],(1,-1),(F(5),2,{(1,-1)}))
    check(2,7,[(F(2,3),F(-3,4)),(F(3,5),F(1,6)),(F(-2,7),F(4,5))],(1,-2))
