"""Deterministic whole-shell carry decoding vs exhaustive original graph residues.

Fixed panel: every Gaussian slope H=1+S*K for S=1,2,4,8 and M=1,2,4;
then six specified quartic slopes. No external dependencies.
"""

from collections import Counter
from itertools import product
from math import isqrt


def norm(x):
    return sum(a*a for a in x)


def multiply(a, b):
    n = len(a)
    c = [0]*n
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            k = i+j
            c[k % n] += u*v*(1 if k < n else -1)
    return tuple(c)


def divide_pi(a):
    # a=(1-X)b implies a_0=b_0+b_(n-1), a_j=b_j-b_(j-1).
    first = a[0] - sum(a[1:])
    if first & 1:
        return None
    b = [first//2]
    for v in a[1:]:
        b.append(b[-1]+v)
    return tuple(b)


def unit_inverse(a, M):
    n = len(a)
    one = (1,) + (0,)*(n-1)
    z = one
    # An odd-augmentation element a satisfies a^n=1 mod 2.
    for _ in range(n-1):
        z = tuple(v % 2 for v in multiply(z, a))
    precision = 2
    while precision < M:
        precision = min(precision**2, M)
        az = multiply(a, z)
        correction = tuple(2*i-j for i,j in zip(one,az))
        z = tuple(v % precision for v in multiply(z,correction))
    assert tuple(i % M for i in multiply(a,z)) == one
    return z


def integer_ball(n, bound):
    def visit(prefix, remaining):
        if len(prefix) == n:
            yield tuple(prefix)
            return
        h = isqrt(remaining)
        for a in range(-h,h+1):
            yield from visit(prefix+[a], remaining-a*a)
    return visit([], bound)


def coarse_coset_ball(x0, stride, z, S, bound):
    # Price exactly ||2x+Sz||² <= bound on the coarse coset x0+stride*Z^n.
    # The residual congruence is tested outside this recursive interval scan.
    def visit(i, prefix, remaining):
        if i == len(z):
            yield tuple(prefix)
            return
        step = 2*stride
        offset = 2*x0[i] + S*z[i]
        h = isqrt(remaining)
        low, high = -((h+offset)//step), (h-offset)//step
        for k in range(low,high+1):
            value = offset + step*k
            yield from visit(i+1, prefix+[x0[i]+stride*k], remaining-value*value)
    return visit(0, [], bound)


def carry_shell(K, S, M):
    n = len(K)
    zero = (0,)*n
    nt = n*(M.bit_length()-1)
    valuation, unit = 0, K
    while valuation < nt:
        divided = divide_pi(unit)
        if divided is None:
            break
        valuation += 1
        unit = divided
    inverse = unit_inverse(unit,M) if valuation < nt else None
    # (M):(K) = pi^(nt-valuation), enclosing the ideal between two cubes.
    stride = 1 << ((nt-valuation)//n)
    best = 2*min(M,2*stride)**2
    winner = set()
    counts = Counter()
    for z in integer_ball(n, 2*best//(S*S)):
        counts["initial carry candidates"] += 1
        budget = 2*best - S*S*norm(z)
        if budget < 0:
            continue
        if inverse is None:
            if any(c % M for c in z):
                continue
            x0 = zero
        else:
            w = z
            for _ in range(valuation):
                w = divide_pi(w)
                if w is None:
                    break
            if w is None:
                continue
            x0 = tuple(i % M for i in multiply(inverse,w))
        counts["solvable carries priced"] += 1
        for x in coarse_coset_ball(x0, stride, z, S, budget):
            counts["coarse representatives"] += 1
            if (x == zero and z == zero) or any((u-v) % M for u,v in zip(multiply(K,x),z)):
                continue
            y = tuple(u + S*v for u,v in zip(x,z))
            cost = norm(x) + norm(y)
            assert 2*cost == norm(tuple(2*u+S*v for u,v in zip(x,z))) + S*S*norm(z)
            if cost < best:
                best, winner = cost, set()
            if cost == best:
                winner.add((x,y))
    assert winner
    return best, winner, counts


def closest_lifts(r, Q):
    if 2*r == Q:
        return (r,-r)
    return (r,) if 2*r < Q else (r-Q,)


def direct_shell(H, Q):
    # Price every residue x mod Q in the original graph, with all midpoint
    # ties. For the zero residue the cheapest NONZERO lifts are +/-Q axes.
    n = len(H)
    best = Q*Q
    winners = set()
    for j in range(2*n):
        for sign in (-1,1):
            word = tuple(sign*Q*int(i == j) for i in range(2*n))
            winners.add((word[:n],word[n:]))
    # Independently form columns by signed shifts, then add each scaled
    # column in parallel to its matching output position.
    columns = [tuple(H[(i-j) % n]*(1 if i >= j else -1) for i in range(n))
               for j in range(n)]
    for x in product(range(Q), repeat=n):
        if not any(x):
            continue
        y = tuple(sum(x[j]*columns[j][i] for j in range(n)) % Q for i in range(n))
        choices = [closest_lifts(a,Q) for a in x+y]
        cost = sum(a[0]**2 for a in choices)
        if cost > best:
            continue
        if cost < best:
            best, winners = cost, set()
        for w in product(*choices):
            winners.add((w[:n], w[n:]))
    return best, winners


def compare(K, S, M):
    H = tuple((int(i == 0) + S*a) % (S*M) for i,a in enumerate(K))
    best, shell, counts = carry_shell(K,S,M)
    direct_value, direct = direct_shell(H,S*M)
    assert (best,shell) == (direct_value,direct), (K,S,M,best,direct_value,shell ^ direct)
    nonzero = sum(x != y for x,y in shell)
    if S > 2*M or (S == 2*M and M >= 2):
        assert nonzero == 0
    return best, len(shell), nonzero, counts


if __name__ == "__main__":
    panel = [(K,S,M) for S in (1,2,4,8) for M in (1,2,4)
             for K in product(range(M), repeat=2)]
    panel += [(K,2,4) for K in [(0,0,0,0),(1,0,0,0),(0,1,0,0),
                                (1,1,1,0),(2,2,0,0)]]
    panel += [((1,1,0,1),4,4)]
    controls = {((0,0),2,1), ((1,0),4,4), ((1,0),8,4), ((1,1,0,1),4,4)}
    tally, branch_totals = Counter(), Counter()
    for K,S,M in panel:
        best, ties, nonzero, counts = compare(K,S,M)
        tally["graphs"] += 1
        tally["direct residue tuples priced"] += (S*M)**len(K)
        tally["total signed minima"] += ties
        tally["all minima have zero carry"] += nonzero == 0
        tally["both kinds of minimizer"] += 0 < nonzero < ties
        tally["all minima have nonzero carry"] += nonzero == ties
        branch_totals.update(counts)
        if (K,S,M) in controls:
            print(f"n={len(K)} S={S} M={M} K={K}: min={best}, signed ties={ties}, "
                  f"nonzero-carry minima={nonzero}")
        if (K,S,M) == ((1,0),4,4):
            assert (best,ties,nonzero) == (10,4,4)
        if (K,S,M) == ((0,0),2,1):
            assert (best,ties,nonzero) == (2,8,4)
    print("; ".join(f"{key}={value}" for key,value in tally.items()))
    print("; ".join(f"{key}={value}" for key,value in branch_totals.items()))
