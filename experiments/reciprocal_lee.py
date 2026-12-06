"""Lee decoding from reciprocal odd moments and one parity bit in a dyadic ring."""
from itertools import product
from math import comb, isqrt
from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_mat


class OddChecks:
    def __init__(self, n, p, k):
        if n < 2 or n & (n-1) or p % (2*n) != 2*n-1 or not 1 <= 2*k <= n or 2*k >= p:
            raise ValueError("Expected dyadic length, reciprocal prime and distinct odd checks")
        self.n, self.p, self.k = n, p, k
        self.field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([1, 0, 1]), var="i")
        self.poly = fq_default_poly_ctx(self.field)
        for j in range(p):
            root = (self.field.gen()+j) ** ((p*p-1)//(2*n))
            if root ** n == -self.field.one():
                break
        else:
            raise ArithmeticError("Example root search failed")
        self.locators = [root**j for j in range(2*n)]
        self.tests = [[a**(2*j+1) for a in self.locators[:n]] for j in range(k)]

    def checks(self, word):
        return tuple(sum((a*c for a,c in zip(row, word) if c), self.field.zero())
                     for row in self.tests)

    def series(self, checks):
        terms = [self.field.one()]
        for j in range(1, 2*self.k+1):
            acc = sum((checks[l]*terms[j-2*l-1] for l in range((j+1)//2)), self.field.zero())
            terms.append(2*acc/self.field(j))
        return terms

    def denominator(self, checks, parity):
        d = 2*self.k - parity
        rows = []
        for reverse, moments in ((False, checks), (True, [s**self.p for s in checks])):
            series = self.series(moments)
            for j in range(1, 2*self.k+1):
                row = [self.field.zero() for _ in range(d+1)]
                for h in range(min(j,d)+1):
                    row[h] = -series[j-h]
                    if j == h:
                        row[h] += (-1)**h
                if reverse:
                    row.reverse()
                # Normalize D(0)=1 and expand the equations in the basis (1,i).
                co = [tuple(map(int, a.to_list())) for a in row]
                real, imag = [], []
                for a,b in co[1:]:
                    real.extend((a,-b))
                    imag.extend((b,a))
                rows.extend((real+[-co[0][0]], imag+[-co[0][1]]))
        echelon, rank = nmod_mat(rows,self.p).rref()
        sol = [0]*(2*d)
        for i in range(rank):
            col = next(j for j in range(2*d+1) if echelon[i,j])
            if col == 2*d:
                return None
            sol[col] = int(echelon[i,2*d])
        coefficients = [self.field.one()] + [self.field(sol[2*j:2*j+2]) for j in range(d)]
        den = self.poly(coefficients)
        num = self.poly([v*((-1)**i) for i,v in enumerate(coefficients)])
        return den // den.gcd(num)

    def decode(self, checks, parity):
        den = self.denominator(checks, parity)
        if den is None:
            return None
        word = [0]*self.n
        for j, a in enumerate(self.locators):
            point = self.locators[-j % (2*self.n)]
            while den.degree() and den(point) == self.field.zero():
                den //= self.poly([self.field.one(), -a])
                word[j % self.n] += 1 if j < self.n else -1
        if den.degree() or sum(map(abs,word)) > 2*self.k or sum(word) % 2 != parity:
            return None
        return tuple(word) if self.checks(word) == tuple(checks) else None


def lee_ball(n, radius):
    def visit(prefix, left):
        if len(prefix) == n:
            yield tuple(prefix)
        else:
            for x in range(-left, left+1):
                yield from visit(prefix+[x], left-abs(x))
    yield from visit([],radius)


def main():
    small = OddChecks(4, 7, 1)
    true = {(small.checks(w), sum(w)%2):w for w in lee_ball(4,2)}
    assert len(true) == 41
    for a,b,s in product(range(7),range(7),range(2)):
        key = ((small.field([a,b]),),s)
        assert small.decode(*key) == true.get(key)
    print("n=4, p=7, k=1: all 98 parity-syndromes checked")

    medium = OddChecks(8, 31, 2)
    count = 0
    for w in lee_ball(8,4):
        assert medium.decode(medium.checks(w),sum(w)%2) == w
        count += 1
    print(f"n=8, p=31, k=2: all {count} words of Lee weight at most four recovered")

    large = OddChecks(64, 127, 12)
    error = [0]*64
    for j in range(17):
        error[(5*j+2)%64] = (-1)**j
    error[59] = -2
    checks = large.checks(error)
    assert large.decode(checks,sum(error)%2) == tuple(error)
    assert sum(x*x for x in error) == 21
    print("n=64, p=127, k=12: tag weight 24, residual squared 21, graph minimum 45")

    n, p, k = 65536, 131071, 22
    assert all(p % i for i in range(2,isqrt(p)+1)) and p == 2*n-1
    words, syndromes = comb(n,4*k), p**(2*k)
    print("n=65536, p=131071, k=22: a weight-88 fiber has at least 2^"
          + str((words//syndromes).bit_length()-1) + " words")


if __name__ == "__main__":
    main()
