"""Positive rational cubatures for four parities of two projected coordinates.

Targets are the moments of the uniform measure on the full 63-sphere of
squared radius 3970 in R^64. Every weight and every comparison is exact.
"""

from fractions import Fraction as F
from math import isqrt, lcm, prod


D, R2, N, Q, H = 64, 3970, 32, 4096, 63
EVEN = [(a, k-a) for k in range(4) for a in range(k+1)]
ALL = [(a, k-a) for k in range(7) for a in range(k+1)]


def sphere_moment(i, j):
    if i % 2 or j % 2:
        return F(0)
    i, j = i//2, j//2
    return F(R2**(i+j) * prod(range(1, 2*i, 2)) * prod(range(1, 2*j, 2)),
             prod(D+2*t for t in range(i+j)))


def solve(matrix, rhs):
    n = len(rhs)
    rows = [[F(v) for v in row] + [target] for row,target in zip(matrix,rhs)]
    for col in range(n):
        pivot = next(i for i in range(col,n) if rows[i][col])
        rows[pivot], rows[col] = rows[col], rows[pivot]
        div = rows[col][col]
        rows[col] = [v/div for v in rows[col]]
        for i in range(n):
            if i != col and rows[i][col]:
                scale = rows[i][col]
                rows[i] = [u-scale*v for u,v in zip(rows[i],rows[col])]
    return [row[-1] for row in rows]


def certify(label):
    limit = isqrt(R2)
    nodes = [(x,y) for x in range(-limit,limit+1) for y in range(-limit,limit+1)
             if (x % 2,y % 2) == label and x*x+y*y < R2]
    boundary = sum((x % 2,y % 2) == label and x*x+y*y == R2
                   for x in range(-limit,limit+1) for y in range(-limit,limit+1))
    # Build G from quadrant sums, then validate all moments against signed
    # points separately, including monomials with odd exponents.
    sums = {(a,k-a): 0 for k in range(7) for a in range(k+1)}
    for x,y in nodes:
        if x < 0 or y < 0:
            continue
        w = (R2-x*x-y*y)**30 * (1 + (x != 0)) * (1 + (y != 0))
        for a,b in sums:
            sums[a,b] += w*x**(2*a)*y**(2*b)
    G = [[sums[a+c,b+d] for c,d in EVEN] for a,b in EVEN]
    target = [sphere_moment(2*a,2*b) for a,b in EVEN]
    coeff = solve(G, target)
    denominator = lcm(*(v.denominator for v in coeff))
    numerator = [int(v*denominator) for v in coeff]
    total = {pair: 0 for pair in ALL}
    min_multiplier, max_multiplier = None, None
    for x,y in nodes:
        p = sum(c*x**(2*a)*y**(2*b) for (a,b),c in zip(EVEN,numerator))
        assert p > 0
        weight = p*(R2-x*x-y*y)**30
        for i,j in ALL:
            total[i,j] += weight*x**i*y**j
        min_multiplier = p if min_multiplier is None else min(min_multiplier,p)
        max_multiplier = p if max_multiplier is None else max(max_multiplier,p)
    assert all(F(total[i,j],denominator) == sphere_moment(i,j) for i,j in ALL)
    # Compare the correction factor to 1 after normalizing the original
    # positive radial weights to a probability distribution.
    Z = sums[0,0]
    error = max(abs(Z*min_multiplier-denominator),abs(Z*max_multiplier-denominator))
    assert 0 < error < denominator
    digits = 0
    while error*10**(digits+1) < denominator:
        digits += 1
    return len(nodes), boundary, digits


if __name__ == "__main__":
    # At squared energy <=R2, Cauchy gives |y_i-H x_i|<=sqrt((1+H²)R2)<Q.
    # The graph congruence forces exact equality at every site.
    assert 1+H*H == R2 and R2*(1+H*H) < Q*Q and D == 2*N
    shell = {(a,b): 0 for a in range(2) for b in range(2)}
    for i in range(N):
        for sign in (-1,1):
            label = (sign*int(i == 0) % 2,sign*int(i == 1) % 2)
            shell[label] += 1
    assert shell == {(0,0):60, (0,1):2, (1,0):2, (1,1):0}
    print(f"D={D}, n={N}, H={H}, Q={Q}, minimum={R2}, signed minima={sum(shell.values())}")
    print("label  shell  positive interior nodes  boundary nodes  normalized multiplier error")
    for label in sorted(shell):
        support, boundary, digits = certify(label)
        print(f"{label}  {shell[label]:>5}  {support:>23}  {boundary:>14}  <10^-{digits}")
    print(f"All {len(ALL)} monomials through degree six agree exactly on each label.")
