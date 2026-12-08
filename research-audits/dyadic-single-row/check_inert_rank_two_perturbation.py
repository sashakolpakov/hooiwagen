"""Exact degree-four rank-two replay. Run with python3; all arithmetic is in memory."""
from collections import Counter
from itertools import product

# In Z[s], s^2=2 and s=zeta_8-zeta_8^3.
def mul(u, v):
    a, b = u
    c, d = v
    return (a*c + 2*b*d, a*d + b*c)

def add(u, v):
    return tuple(a+b for a, b in zip(u, v))

def scale(c, u):
    return tuple(c*x for x in u)

def hermitian_square(u):
    # u times its conjugate in the power basis of Z[zeta_8].
    a, b, c, d = u
    return (sum(x*x for x in u), a*b + b*c + c*d - a*d)

def lift(root, precision):
    modulus = 7
    for _ in range(1, precision):
        root = next(x for x in range(root, 7*modulus, modulus)
                    if (x*x-2) % (7*modulus) == 0)
        modulus *= 7
    return root

precision = 12
roots = [lift(i, precision) for i in (4, 3)]  # delta=3+s has valuations 1,0.
def valuations(u):
    result = []
    for root in roots:
        residue = (u[0] + root*u[1]) % (7**precision)
        assert residue, "increase precision to price this valuation"
        valuation = 0
        while residue % 7 == 0:
            residue //= 7
            valuation += 1
        result.append(valuation)
    return tuple(result)

N, D, delta = 7**8, 15, (3, 1)
# H=[[2,1],[1,1]], det H=1, row f=(1,D).
gamma = 1 - 2*D + 2*D*D
h00, h01, h11 = (add((2*N,0),delta), add((N,0),scale(D,delta)),
                 add((N,0),scale(D*D,delta)))
det = add(mul(h00,h11), scale(-1,mul(h01,h01)))
assert det == scale(N, add((N,0),scale(gamma,delta)))
assert valuations(det) == (9,8)

counts, patterns, seen, winners = Counter(), Counter(), set(), []
best = None
# x,z=x+y in Z^4. Each coefficient lies in {-1,0,1} through grade two.
for entries in product((-1,0,1), repeat=8):
    x,z = entries[:4], entries[4:]
    h = add(hermitian_square(x),hermitian_square(z))
    if not (1 <= h[0] <= 2):
        continue
    counts[h[0]] += 1
    f = tuple((1-D)*u+D*v for u,v in zip(x,z))
    assert any(f) and f not in seen
    seen.add(f)
    f_norm = hermitian_square(f)
    old_vals = valuations(f_norm)
    assert all(x % 2 == 0 for x in old_vals)
    new_profile = add(scale(N,h),mul(delta,f_norm))
    new_vals = valuations(new_profile)
    assert new_vals == (old_vals[0]+1,old_vals[1])
    patterns[new_vals] += 1
    if best is None or new_profile[0] < best:
        best, winners = new_profile[0], []
    if new_profile[0] == best:
        winners.append(entries)

# delta>0 everywhere. All source words of grade >=2 have new grade >=2N.
assert best == N+588 < 2*N and len(winners) == 8
assert all(all(z == 0 for z in w[4:]) for w in winners)
assert counts == {1:16,2:112} and best//N == 1
print("source grade counts", sorted(counts.items()))
print("perturbed valuation pairs (4,3 mod 7)", sorted(patterns.items()))
print("gamma", gamma, "determinant valuations", valuations(det))
print("perturbed minimum", best, "decoded grade", best//N, "winners", len(winners))
