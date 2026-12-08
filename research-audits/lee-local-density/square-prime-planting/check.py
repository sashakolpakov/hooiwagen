"""Complete squared-prime four-block floor census, including all primitive roots."""
from collections import Counter
from itertools import product
from math import gcd, isqrt


n, p, period = 256, 65537, 32
# Lexicographically first residues of types (0,1,2,3) mod 4 starting at 0
# with distinct directed differences and no adjacent residues mod period.
residues = (0, 5, 2, 11)
diffs = {(a-b) % period for a in residues for b in residues if a != b}
assert len(diffs) == 12 and 1 not in diffs
assert all(c % 4 == i for i, c in enumerate(residues))
assert 1+n*n == p and all(p % d for d in range(2, isqrt(p)+1))
primitive = next(pow(a,(p-1)//(2*n),p) for a in range(1,p)
                 if pow(pow(a,(p-1)//(2*n),p),n,p)==p-1)
positions = [list(range(c,2*n,period)) for c in residues]
assert all(len(sites)==16 for sites in positions)
units = [u for u in range(2*n) if gcd(u,2*n)==1]
orders = Counter(u % period for u in units)
worst = Counter()
for u, multiplicity in sorted(orders.items()):
    # Changing u by a multiple of 'period' permutes the choices within
    # each block, because all 2n-th exponents in that class are present.
    root = pow(primitive,u,p)
    moment = [[tuple(pow(root,j*b,p) for b in (1,3,5)) for j in sites]
              for sites in positions]
    fibers = [Counter() for _ in range(3)]
    for a,b,c,d in product(*moment):
        s=tuple((a[i]+b[i]+c[i]+d[i]) % p for i in range(3))
        for k, table in enumerate(fibers,1):
            table[s[:k]]+=1
    rows=[(len(t), max(t.values()), sum(h*(h-1)//2 for h in t.values()))
          for t in fibers]
    assert all(sum(t.values())==16**4 for t in fibers)
    print(f"u={u:2}, roots={multiplicity}, (occupied,peak,collision pairs) at k=1,2,3: {rows}")
    for k, (_,peak,_) in enumerate(rows,1):
        worst[k]=max(worst[k],peak)
print(f"degree={n}, prime={p}, primitive={primitive}, sites={residues}, "
      f"floor_words={16**4}, primitive_roots={len(units)}, worst_peak={dict(worst)}")
