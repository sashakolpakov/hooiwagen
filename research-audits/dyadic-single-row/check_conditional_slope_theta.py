"""Compare exact prefix-averaged theta with all 256 degree-four multipliers."""

from functools import cache
from itertools import product
from math import isqrt


N, Q, CAP = 4, 4, 6
H = N * (Q.bit_length() - 1)
ZERO = (0,) * N
ONE = (1, 0, 0, 0)
RING = list(product(range(Q), repeat=N))


def ring_product(x, y):
    out = [0] * N
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[(i+j) % N] += a*b if i+j < N else -a*b
    return tuple(a % Q for a in out)


def ring_sum(x, y):
    return tuple((a+b) % Q for a, b in zip(x, y))


def add(f, g):
    return tuple(a+b for a, b in zip(f, g))


def scale(f, c):
    return tuple(c*a for a in f)


def mul(f, g):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1)) for i in range(CAP+1))


@cache
def theta(c, j):
    factor, cutoff = 1 << (j // N), j % N
    table = []
    for ci in c:
        row = [[0] * (CAP+1) for _ in range(2)]
        for x in range(-isqrt(CAP), isqrt(CAP)+1):
            if (x-ci) % factor == 0:
                row[((x-ci) // factor) % 2][x*x] += 1
        table.append(row)
    while len(table) > 1:
        m = len(table) // 2
        next_table = []
        for (a0, a1), (b0, b1) in zip(table[:m], table[m:]):
            if cutoff < m:
                next_table.append((add(mul(a0,b0), mul(a1,b1)),
                                   add(mul(a0,b1), mul(a1,b0))))
            else:
                next_table.append((mul(a0,b0), mul(a1,b1)))
        table = next_table
        cutoff %= m
    return add(*table[0])


def predicted(s, ell, powers):
    end = theta(ZERO, H)
    out = scale(mul(end, end), 1 << (H-ell))
    for j in range(H):
        if ell == 0:
            a = theta(ZERO, j)
            diff = add(a, scale(theta(ZERO, j+1), -1))
            out = add(out, scale(mul(diff, a), 1 << j))
            continue
        k = min(H, j+ell)
        reps = [powers[j]]
        for i in range(j+1, k):
            reps += [ring_sum(c, powers[i]) for c in reps]
        for c in reps:
            term = mul(theta(c, k), theta(ring_product(s, c), k))
            out = add(out, scale(term, 1 << (k-ell)))
    return out


def direct_tables():
    points, residues = [], {}
    for x in product(range(-isqrt(CAP), isqrt(CAP)+1), repeat=N):
        energy = sum(a*a for a in x)
        if energy <= CAP:
            points.append((x, energy))
            r = tuple(a % Q for a in x)
            residues.setdefault(r, [0]*(CAP+1))[energy] += 1
    tables = {}
    for s in RING:
        counts = [0]*(CAP+1)
        for x, energy in points:
            for j, ways in enumerate(residues.get(ring_product(s, x), ())):
                if energy+j <= CAP:
                    counts[energy+j] += ways
        tables[s] = counts
    return tables


def main():
    powers = [ONE]
    for _ in range(H):
        powers.append(ring_product(powers[-1], (1,1,0,0)))
    ideals = [{ring_product(power, s) for s in RING} for power in powers]
    tables = direct_tables()
    for s in (ZERO, (3,1,2,1), (1,1,0,0)):
        for ell in range(H+1):
            members = [z for z in RING
                       if tuple((a-b) % Q for a,b in zip(z,s)) in ideals[ell]]
            assert len(members) == 1 << (H-ell)
            observed = tuple(map(sum, zip(*(tables[z] for z in members))))
            assert predicted(s, ell, powers) == observed
        print(f"slope {s}: exact grade 0..{CAP} for all {H+1} prefix depths")
    print("sum over all 256 multipliers:", predicted(ZERO, 0, powers))


if __name__ == "__main__":
    main()
