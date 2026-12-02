"""Find every weight-four pivot solution on one fixed split-prime native input."""
from functools import lru_cache
from itertools import combinations, product
from math import isqrt

p, w, n = 120193, 83888, 64
assert all(p % q for q in range(2, isqrt(p)+1))
assert pow(w, n, p) == p-1
powers = [pow(w, j, p) for j in range(n)]
# The only other nonzero shape through squared length four is a lone ±2.
assert all(2 * power % p for power in powers)

def anchored(weight):
    if weight == 1:
        return
    signed = {a*powers[j] % p:(j,a) for j in range(1,n) for a in (-1,1)}
    for tail in combinations(range(1,n), weight-2):
        for signs in product((-1,1), repeat=weight-2):
            last = signed.get((-1-sum(a*powers[j] for j,a in zip(tail,signs))) % p)
            if last and last[0] > (tail[-1] if tail else 0):
                yield ((0,1),)+tuple(zip(tail,signs))+(last,)

assert all(not list(anchored(i)) for i in range(1,4))
shell = list(anchored(4))
assert len(shell) == 4
assert all(len({j % 4 for j,a in x}) == 4 for x in shell)
theta = pow(w,4,p)
units = {a*pow(theta,j,p) % p:(j,a) for j in range(16) for a in (-1,1)}
assert len(units) == 32
odd_part = p-1
order = 0
while odd_part % 2 == 0:
    order += 1
    odd_part //= 2
assert pow(w,(p-1)//2,p) == p-1  # certified quadratic nonresidue

def square_roots(a):
    if pow(a,(p-1)//2,p) != 1:
        return ()
    c = pow(w,odd_part,p)
    t = pow(a,odd_part,p)
    root = pow(a,(odd_part+1)//2,p)
    m = order
    while t != 1:
        i = 1
        t2 = t*t % p
        while t2 != 1:
            t2 = t2*t2 % p
            i += 1
        assert i < m
        b = pow(c,1<<(m-i-1),p)
        root = root*b % p
        c = b*b % p
        t = t*c % p
        m = i
    assert root*root % p == a
    return (root,-root % p)

@lru_cache(None)
def one_fourth_root(a):
    return min((u for t in square_roots(a) for u in square_roots(t)), default=None)

found = []
for z0,z1,z2 in product(units,repeat=3):
    linear = (z0+w*z1+w*w*z2) % p
    if linear == 0:
        continue
    forced = -pow(w,3,p)*z1*z2*pow(z0*linear,-1,p) % p
    u = one_fourth_root(forced)
    if u is None:
        continue
    z3 = z1*z2*pow(pow(u,4,p)*z0,-1,p) % p
    if z3 not in units:
        continue
    z = [z0,z1,z2,z3]
    assert sum(pow(w,i,p)*y for i,y in enumerate(z)) % p == 0
    reconstructed = tuple(sorted((4*units[y][0]+i,units[y][1]) for i,y in enumerate(z)))
    found.append(reconstructed)
assert len(set(found)) == 128
assert set(x for x in found if (0,1) in x) == set(shell)
f = ((0,1),(2,1),(11,-1),(37,-1))
assert f in found

def root_shift(word, steps):
    return tuple(sorted(((j + steps) % n, a * (-1) ** ((j + steps) // n))
                        for j, a in word))

assert set(found) == {root_shift(f, j) for j in range(2 * n)}
fixed_mask_hits = []
for j in range(2 * n):
    blocks = [0] * 4
    for index, sign in root_shift(f, j):
        blocks[index % 4] += sign * pow(theta, index // 4, p)
    if (27736 * blocks[0] * blocks[3] - blocks[1] * blocks[2]) % p == 0:
        fixed_mask_hits.append(j)
assert fixed_mask_hits == list(range(0, 2 * n, 4))
z = [1,54632,1,22848]
assert (z[0]*z[3]-z[1]*z[2])%p == 88409
assert one_fourth_root(27736) == 18294
assert pow(18294,4,p) == 27736 == z[1]*z[2]*pow(z[0]*z[3],-1,p)%p
print(f"n={n}, p={p}, root={w}, minimum 4, {len(found)} actual lifts, "
      f"{len(shell)} anchored minima, no ungauged rank-one minimum; "
      "new gauge u=18294.")
