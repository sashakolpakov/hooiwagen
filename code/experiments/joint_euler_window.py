"""Window counts from separate child jets in F_17[beta]/(beta²−3).

The solver uses scaled Krylov derivatives as its primitive dictionary. A
separate reference enumeration checks every polynomial identity coefficient.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, isqrt


P, Q = 17, 289
assert all(i*i % P != 3 for i in range(P))


def elt(real, imag=0):
    return real % P + P*(imag % P)


def table(op):
    return [[op(a % P, a // P, b % P, b // P) for b in range(Q)] for a in range(Q)]


ADD = table(lambda a,b,c,d: elt(a+c,b+d))
SUB = table(lambda a,b,c,d: elt(a-c,b-d))
MUL = table(lambda a,b,c,d: elt(a*c+3*b*d,a*d+b*c))


def power(a, k):
    assert a
    result = 1
    k %= Q-1
    while k:
        if k % 2:
            result = MUL[result][a]
        a = MUL[a][a]
        k //= 2
    return result


INV = [0] + [power(a,-1) for a in range(1,Q)]


def krylov(source):
    """Berlekamp--Massey, returning the monic polynomial, constant first."""
    poly, previous, length, gap, delta = [1], [1], 0, 1, 1
    for n, value in enumerate(source):
        error = value
        for j in range(1,length+1):
            error = ADD[error][MUL[poly[j]][source[n-j]]]
        if error == 0:
            gap += 1
            continue
        old = poly[:]
        multiplier = MUL[error][INV[delta]]
        poly += [0] * max(0, len(previous)+gap-len(poly))
        for j, coeff in enumerate(previous):
            poly[j+gap] = SUB[poly[j+gap]][MUL[multiplier][coeff]]
        if 2*length <= n:
            length, previous, delta, gap = n+1-length, old, error, 1
        else:
            gap += 1
    return list(reversed(poly[:length+1]))


def evaluate(poly, x):
    result = 0
    for c in reversed(poly):
        result = ADD[MUL[result][x]][c]
    return result


def solve_square(matrix, target):
    n = len(target)
    rows = [row[:] + [v] for row,v in zip(matrix,target)]
    for j in range(n):
        pivot = next((i for i in range(j,n) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[j], rows[pivot] = rows[pivot], rows[j]
        inv = INV[rows[j][j]]
        rows[j] = [MUL[x][inv] for x in rows[j]]
        for i in range(n):
            factor = rows[i][j]
            if i != j and factor:
                rows[i] = [SUB[x][MUL[factor][y]] for x,y in zip(rows[i],rows[j])]
    return [row[-1] for row in rows]


def moments(terms, order):
    result = [0]*(order+1)
    for amplitude, eigenvalue in terms:
        for j in range(order+1):
            result[j] = ADD[result[j]][amplitude]
            amplitude = MUL[amplitude][eigenvalue]
    return result


@lru_cache(None)
def binomial_row(degree):
    return [comb(degree,j) % P for j in range(degree+1)]


def leibniz(left, right):
    result = []
    for k in range(len(left)):
        acc = 0
        for j,c in enumerate(binomial_row(k)):
            acc = ADD[acc][MUL[c][MUL[left[j]][right[k-j]]]]
        result.append(acc)
    return result


def jets(left, right, lo, hi, x, y, order):
    # F=A(XY) B(X) (1+Y+...+Y^(hi-lo)); T=D−beta*hi.
    a = moments(((power(MUL[x][y],g), elt(g,g)) for g in left),order)
    b = moments(((power(x,g), elt(g)) for g in right),order)
    slack = moments(((power(y,j), elt(0,j-hi)) for j in range(hi-lo+1)),order)
    return leibniz(leibniz(a,b),slack)


def trained_window(left, right, lo, hi):
    bound = min(Q-1, len(left)*len(right)*(hi-lo+1))
    order = 2*bound + 2
    probes = [(elt(2,1),elt(3,4)), (elt(5,7),elt(2,6)), (elt(8,3),elt(11,1))]
    samples = [(x,jets(left,right,lo,hi,x,y,order)) for x,y in probes]
    # At generic points the monic foreign-mode polynomial is the same.
    polynomials = [krylov(data[1:1+2*bound]) for _,data in samples]
    poly = max(polynomials,key=len)
    assert poly[0] != 0
    m = len(poly)-1
    coefficients = [MUL[SUB[0][v]][INV[poly[0]]] for v in poly[1:]]
    fit_values = []
    for x,data in samples:
        # G_i=X^(p*(i+1)) T^i F; D annihilates the first factor.
        scale = [power(x,P*(i+1)) for i in range(m)]
        matrix = [[MUL[scale[i]][data[r+i+2]] for i in range(m)] for r in range(m)]
        fitted = solve_square(matrix,data[1:m+1])
        if fitted is not None:
            fit_values.append(tuple(fitted))
            assert [MUL[v][s] for v,s in zip(fitted,scale)] == coefficients
        for r in range(len(data)-m-1):
            right_jet = 0
            for i,b in enumerate(coefficients):
                right_jet = ADD[right_jet][MUL[b][data[r+i+2]]]
            assert right_jet == data[r+1]
    assert fit_values
    data = jets(left,right,lo,hi,1,1,m)
    result = data[0]
    for i,b in enumerate(coefficients):
        result = SUB[result][MUL[b][data[i+1]]]
    assert result < P
    return result, poly, len(fit_values), len(set(fit_values))>1


def audit(left, right, lo, hi, poly, count):
    physical = Counter((a+b,a+j) for a,b in product(left,right) for j in range(hi-lo+1))
    for (u,v),coeff in physical.items():
        diagonal = elt(u,v-hi)
        assert MUL[coeff % P][MUL[diagonal][evaluate(poly,diagonal)]] == 0
    matched = sum((a+b) % P == 0 and lo <= a % P <= hi for a,b in product(left,right))
    assert matched == count
    return len(physical)


def aggregate_mask_control(left, right, lo, hi, poly, total):
    """Keep one previously fitted primitive for F, then price a pair of new masks."""
    left_parts = [[a for a in left if a >= 0],[a for a in left if a < 0]]
    x,y = elt(2,1),elt(3,4)
    masked = [jets(part,right,lo,hi,x,y,2) for part in left_parts]
    h0,h1 = masked
    wronskian = SUB[MUL[h0[1]][h1[2]]][MUL[h1[1]][h0[2]]]
    if not wronskian:
        return None
    # W != 0 proves that neither individual TF_i belongs to K0*(TF).
    # The retained primitive G is the learned sum of scaled generators, with
    # T²G = TF_0+TF_1. This single relation leaves one unknown marginal.
    coefficients = [MUL[SUB[0][v]][INV[poly[0]]] for v in poly[1:]]
    data = jets(left,right,lo,hi,x,y,len(poly)+1)
    derivative = 0
    for j,b in enumerate(coefficients):
        derivative = ADD[derivative][MUL[b][data[j+2]]]
    assert derivative == ADD[h0[1]][h1[1]]
    feasible = [(i,total-i) for i in range(total+1)]
    audited = tuple(sum((a+b) % P == 0 and lo <= a % P <= hi
                        for a,b in product(part,right)) for part in left_parts)
    assert audited in feasible
    return wronskian, feasible, audited


def keys(weights, energy):
    r = isqrt(energy)
    return [sum(a*b for a,b in zip(weights,w))
            for w in product(range(-r,r+1),repeat=len(weights))
            if sum(x*x for x in w) == energy]


def main():
    omega = 2
    assert pow(omega,4,P) == P-1
    # Scan every positive shell up to the fixed test ceiling, all energy splits,
    # and the complete partition into width-three intervals.
    counters, widths, hits = Counter(), Counter(), []
    collective = None
    for energy in range(1,9):
        mass = 0
        for left_e in range(energy+1):
            left = keys((1,omega**2),left_e)
            right = keys((omega,omega**3),energy-left_e)
            if not left or not right:
                continue
            assert len(left)*len(right) < P  # numeric count is the field residue
            for lo in range(0,P,3):
                hi = min(P-1,lo+2)
                count,poly,probes,moving = trained_window(left,right,lo,hi)
                counters["joined monomials in reference audit"] += audit(
                    left,right,lo,hi,poly,count)
                counters["nonempty-child windows"] += 1
                counters["regular training probes"] += probes
                counters["charts with varying invariant coefficients"] += moving
                widths[len(poly)-1] += 1
                if count:
                    hits.append((left_e,energy-left_e,(lo,hi),count))
                    if collective is None:
                        collective = aggregate_mask_control(left,right,lo,hi,poly,count)
                mass += count
        print("physical energy",energy,"marked words",mass)
        if mass:
            break
    print("occupied (child energies, window, count)",hits)
    print("Krylov dimensions",dict(sorted(widths.items())))
    print("work",dict(counters))
    assert collective is not None
    print("one retained primitive (Wronskian, feasible mask counts, audited)",collective)
    assert energy == 5 and mass == 8 and max(widths)>P


if __name__ == "__main__":
    main()
