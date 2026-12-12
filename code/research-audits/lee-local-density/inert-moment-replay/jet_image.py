"""Odd residue-field jets, their p-adic inverse, and two-place coefficient CRT.

Stand-alone exact check for n=4, p=3 in Z/3^a[i], with i^2=-1.
Run with python3 -B jet_image.py. No external packages are needed.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt


class Ring:
    """Pack a+bi as a+q*b; elements are never multiplied as packed integers."""
    def __init__(self, q):
        self.q = q

    def pack(self, a, b):
        return a % self.q + self.q * (b % self.q)

    def parts(self, x):
        return (x % self.q, x // self.q)

    def reduce_from(self, x, source):
        return self.pack(*source.parts(x))

    def add(self, x, y):
        a,b = self.parts(x)
        c,d = self.parts(y)
        return self.pack(a+c,b+d)

    def mul(self, x, y):
        a,b = self.parts(x)
        c,d = self.parts(y)
        return self.pack(a*c-b*d,a*d+b*c)

    def scale(self, x, t):
        a,b = self.parts(x)
        return self.pack(a*t,b*t)

    def power(self, x, t):
        result = 1
        while t:
            if t & 1:
                result = self.mul(result,x)
            x, t = self.mul(x,x), t//2
        return result


field = Ring(3)
plus = [[field.add(i,j) for j in range(9)] for i in range(9)]
times = [[field.mul(i,j) for j in range(9)] for i in range(9)]


def jet_times(left, right):
    out = [0]*len(left)
    for i,x in enumerate(left):
        if x:
            for j in range(len(left)-i):
                out[i+j] = plus[out[i+j]][times[x][right[j]]]
    return tuple(out)


def precision(r):
    q = 3
    while r % 3 == 0:
        q *= 3
        r //= 3
    return q


def invert_matrix(matrix, q):
    """A determinant prime to 3 guarantees a unit pivot after row swaps."""
    n = len(matrix)
    rows = [list(row)+[int(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j,n) if rows[i][j] % 3)
        rows[j],rows[pivot] = rows[pivot],rows[j]
        a = pow(rows[j][j],-1,q)
        rows[j] = [x*a % q for x in rows[j]]
        for i in range(n):
            if i != j:
                t = rows[i][j]
                rows[i] = [(x-t*y)%q for x,y in zip(rows[i],rows[j])]
    return [row[n:] for row in rows]


class Jet:
    def __init__(self, k):
        self.k = k
        self.degree = 2*k
        self.odds = tuple(range(1,2*k,2))
        self.precisions = tuple(precision(r) for r in self.odds)
        self.ring = Ring(max(self.precisions))
        # Project 1+i to its Teichmueller lift. The 3-primary part of
        # the unit group modulo 3^a is killed by this power.
        self.alpha = self.ring.power(self.ring.pack(1,1), 9**k)
        assert self.ring.power(self.alpha,4) == self.ring.pack(-1,0)
        assert field.reduce_from(self.alpha,self.ring) == field.pack(1,1)
        self.powers = [[self.ring.power(self.alpha,r*i) for i in range(4)]
                       for r in self.odds]
        self.picks = []
        self.bound = []
        for orbit in ((1,3),(5,7)):
            choices = [j for j,r in enumerate(self.odds) if r % 8 in orbit]
            j = max(choices,key=lambda i:self.precisions[i]) if choices else None
            self.picks.append(j)
            self.bound.append(self.precisions[j] if j is not None else 1)
        self.common = min(self.bound)
        # Fill an unobserved place by zero, and extend known coefficient
        # pairs arbitrarily to the largest local precision. This gives one
        # representative of every compatible mixed-precision coset.
        rows = []
        for j, fallback in zip(self.picks,(1,5)):
            r = self.odds[j] if j is not None else fallback
            columns = [self.ring.parts(self.ring.power(self.alpha,r*i)) for i in range(4)]
            rows.extend(map(list,zip(*columns)))
        self.inverse = invert_matrix(rows,self.ring.q)
        self.identity = tuple([1]+[0]*self.degree)

    @lru_cache(maxsize=None)
    def axis_jet(self,i,coefficient):
        # (1+zT)/(1-zT) = 1+2 sum_{j>=1} z^j T^j; a negative
        # coefficient uses the opposite locator and the absolute exponent.
        z = field.power(field.pack(1,1),i)
        if coefficient < 0:
            z = field.scale(z,-1)
        factor = tuple([1]+[field.scale(field.power(z,j),2)
                            for j in range(1,self.degree+1)])
        result = self.identity
        e = abs(coefficient)
        while e:
            if e & 1:
                result = jet_times(result,factor)
            e //= 2
            if e:
                factor = jet_times(factor,factor)
        return result

    @lru_cache(maxsize=None)
    def direct_jet(self,word):
        result = self.identity
        for i,x in enumerate(word):
            if x:
                result = jet_times(result,self.axis_jet(i,x))
        return result

    def evaluate(self,word):
        out = []
        for powers,q in zip(self.powers,self.precisions):
            z = 0
            for i,x in enumerate(word):
                z = self.ring.add(z,self.ring.scale(powers[i],x))
            a,b = self.ring.parts(z)
            out.append((a%q,b%q))
        return tuple(out)

    @lru_cache(maxsize=None)
    def from_jet(self,H,change_lift=False):
        """Recover all required moment digits using T H'/(2H) on the jet alone."""
        if len(H) != 2*self.k+1 or H[0] != 1:
            raise ValueError("a unit-constant jet of the requested length is required")
        ring = self.ring
        lifted = []
        for j,z in enumerate(H):
            a,b = field.parts(z)
            if change_lift and j:
                a,b = a+3*(2*j-1),b-3*(j+2)
            lifted.append(ring.pack(a,b))
        # Solve H*D=T*H'/2 coefficient by coefficient; D_0=0.
        D = [0]
        half = pow(2,-1,ring.q)
        for r in range(1,2*self.k):
            v = ring.scale(lifted[r],r*half)
            for i in range(1,r):
                v = ring.add(v,ring.scale(ring.mul(lifted[i],D[r-i]),-1))
            D.append(v)
        return tuple(tuple(z % q for z in ring.parts(D[r]))
                     for r,q in zip(self.odds,self.precisions))

    def representative(self,readings):
        rhs = []
        for j in self.picks:
            rhs.extend(readings[j] if j is not None else (0,0))
        return tuple(sum(x*y for x,y in zip(row,rhs)) % self.ring.q for row in self.inverse)

    def checked(self,H):
        readings = self.from_jet(H)
        word = self.representative(readings)
        return word if self.direct_jet(word) == H else None


def small(k):
    test = Jet(k)
    counts = Counter()
    keys = {}
    for x in product(range(9),repeat=4):
        H = test.direct_jet(x)
        raw = test.evaluate(x)
        assert test.from_jet(H) == raw
        assert test.from_jet(H,True) == raw
        # An independent ideal-congruence key uses only direct evaluation
        # at the highest-precision representative from each observed orbit.
        key = tuple(raw[j] for j in test.picks if j is not None)
        assert keys.setdefault(key,H) == H
        counts[H] += 1
        if test.common > 1:
            y = test.representative(test.from_jet(H))
            assert all((u-v)%test.common==0 for u,v in zip(x,y))
    expected = (81,81) if k==2 else (729,9)
    assert len(keys)==len(counts)==expected[0] and set(counts.values())=={expected[1]}
    assert counts[test.identity]==expected[1]
    assert all(test.checked(H) is not None for H in counts)
    if k==2:
        candidates = ((1,)+h for h in product(range(9),repeat=4))
        rejected = 0
        for H in candidates:
            succeeds = test.checked(H) is not None
            assert succeeds == (H in counts)
            rejected += not succeeds
    else:
        # Changing only the top, even coefficient preserves all extracted
        # odd readings. Re-encoding is necessary to reject the forgery.
        rejected = 0
        for H in counts:
            corrupted = H[:-1]+(plus[H[-1]][1],)
            assert test.from_jet(H) == test.from_jet(corrupted)
            assert test.checked(corrupted) is None
            rejected += 1
    scope = "all normalized candidate jets" if k==2 else "last-coefficient corruptions"
    print(f"k={k} orbit moduli {test.bound}; 6561 coefficient words; {len(counts)} distinct "
          f"jets, uniform fibers {expected[1]}, zero kernel {counts[test.identity]}; "
          f"{rejected} rejected ({scope}); common CRT modulus {test.common}.")


def rounding():
    k, B = 23, 144
    test = Jet(k)
    assert test.common > 2*isqrt(B) and test.bound == [81,27]
    words = [tuple(6*i for i in signs) for signs in product((-1,1),repeat=4)]
    for x in words:
        assert sum(i*i for i in x) == B and sum(map(abs,x)) > k
        H = test.direct_jet(x)
        assert test.from_jet(H) == test.evaluate(x)
        y = test.checked(H)
        assert y is not None
        centered = tuple((v+test.common//2)%test.common-test.common//2 for v in y)
        assert centered == x
    # This valid jet has no word in the requested Euclidean ball.
    bad = (7,7,7,7)
    y = test.checked(test.direct_jet(bad))
    centered = tuple((v+test.common//2)%test.common-test.common//2 for v in y)
    assert centered == bad and sum(v*v for v in centered) > B
    print(f"k={k} orbit moduli {test.bound}; CRT modulus {test.common}; all {len(words)} "
          f"signs of (6,6,6,6) recovered from the jet at energy {B}, Lee weight 24>23; "
          "one genuine off-ball jet rejected.")


if __name__ == "__main__":
    small(2)
    small(3)
    rounding()
