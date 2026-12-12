"""Exact odd-moment lane decoding in four binary-block floor fixtures.

Requires python-flint. Each raw input is a tuple over F_{p^f}. The main
decoder decomposes each input in a different public basis at each odd
exponent and recovers the lanes via Padé or Prony. Exhaustive physical
enumeration is used separately for validation. A deliberately out-of-range
fixture has its own two-symbol list decoder.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product

from flint import fq_default_ctx, nmod_mat


def unique_solution(rows, rhs):
    """Solve a rectangular field system, rejecting nonunique/inconsistent data."""
    dim = len(rows[0])
    table = [list(row) + [value] for row, value in zip(rows, rhs)]
    for column in range(dim):
        candidate = next((i for i in range(column, len(table))
                          if not table[i][column].is_zero()), None)
        if candidate is None:
            return None
        table[column], table[candidate] = table[candidate], table[column]
        scale = table[column][column]
        table[column] = [value / scale for value in table[column]]
        for i, row in enumerate(table):
            if i != column and not row[column].is_zero():
                scale = row[column]
                table[i] = [a - scale*b for a, b in zip(row, table[column])]
    if any(not row[-1].is_zero() for row in table[dim:]):
        return None
    return [table[i][-1] for i in range(dim)]


def eval_poly(coefficients, x):
    value = coefficients[-1]
    for c in reversed(coefficients[:-1]):
        value = value*x+c
    return value


class Fixture:
    def __init__(self, n, p, f, m, d, k):
        self.n, self.p, self.m, self.d, self.k = n, p, m, d, k
        self.N, self.w = n//m, d//m
        self.K = fq_default_ctx(p, f, "a")
        self.zero, self.one = self.K.zero(), self.K.one()
        self.alpha = self.K.gen()**((p**f-1)//(2*n))
        assert self.alpha**n == -self.one
        self.beta = self.alpha**m
        assert self.beta**(n//m) == -self.one
        # For these parameters beta generates the degree-f/m subfield.
        self.base_powers = [self.beta**i for i in range(f//m)]
        assert all(x**(p**(f//m)) == x for x in self.base_powers)
        self.inverses, self.bases = [], []
        self.raw_powers, self.lane_powers = [], []
        for j in range(k):
            odd = 2*j+1
            basis = [self.alpha**(odd*v)*z for v in range(m) for z in self.base_powers]
            columns = [list(map(int,c.to_list())) for c in basis]
            inverse = nmod_mat(list(map(list,zip(*columns))), p).inv()
            self.inverses.append([[int(inverse[i,j]) for j in range(f)] for i in range(f)])
            self.bases.append(basis)
            self.raw_powers.append([self.alpha**(odd*i) for i in range(2*n)])
            self.lane_powers.append([self.beta**(odd*i) for i in range(2*self.N)])

        self.locs = self.lane_powers[0]
        if p > 2*self.w and k >= self.w:
            self.method = "Pade"
        elif k >= 2*self.w:
            self.method = "Prony"
        else:
            assert self.w == 2 and k == 2
            self.method = "two-symbol list"

    def syndrome(self, word):
        return tuple(sum((powers[i] for i in word), self.zero)
                     for powers in self.raw_powers)

    def lane_syndrome(self, word):
        return tuple(sum((powers[i] for i in word), self.zero)
                     for powers in self.lane_powers)

    def pade(self, values):
        # R(T)=D(-T)/D(T), D(T)=prod(1-zT) with distinct signed z.
        w, K = self.w, self.K
        series = [self.one]
        for t in range(1, 2*w+1):
            rhs = sum((2*values[(r-1)//2]*series[t-r]
                       for r in range(1, t+1, 2)), self.zero)
            series.append(rhs / K(t))
        rows, rhs = [], []
        for t in range(1, 2*w+1):
            rows.append([(series[t-i] if t >= i else self.zero)
                         - (K((-1)**t) if t == i else self.zero)
                         for i in range(1,w+1)])
            rhs.append(-series[t])
        coeff = unique_solution(rows,rhs)
        if coeff is None:
            return []
        coeff = [self.one] + coeff
        return [tuple(i for i,z in enumerate(self.locs)
                      if eval_poly(coeff, self.one/z).is_zero())]

    def prony(self, values):
        # z_i=beta^(2i), amplitude = sign * beta^i.
        w = self.w
        rows = [list(values[j:j+w]) for j in range(w)]
        coeff = unique_solution(rows, [-values[j+w] for j in range(w)])
        if coeff is None:
            return []
        poly = coeff + [self.one]
        sites = [i for i,z in enumerate(self.locs[:self.N])
                 if eval_poly(poly,z*z).is_zero()]
        if len(sites) != w:
            return []
        vandermonde = [[self.locs[i]**(2*j) for i in sites] for j in range(w)]
        amps = unique_solution(vandermonde, values[:w])
        if amps is None:
            return []
        word = []
        for i, value in zip(sites, amps):
            if value == self.locs[i]:
                word.append(i)
            elif value == -self.locs[i]:
                word.append(i+self.N)
            else:
                return []
        return [tuple(word)]

    def two_symbol_list(self, values):
        # Outside the uniqueness range. Guess the even-class symbol and read
        # the odd-class symbol from the residual first moment.
        odd_lookup = {self.locs[i]: i for i in range(1,2*self.N,2)}
        out = []
        for i in range(0, 2*self.N, 2):
            other = odd_lookup.get(values[0]-self.locs[i])
            if other is not None:
                out.append((i,other))
        return out

    @lru_cache(maxsize=None)
    def lane_decode(self, values):
        if self.method == "Pade":
            proposed = self.pade(values)
        elif self.method == "Prony":
            proposed = self.prony(values)
        else:
            proposed = self.two_symbol_list(values)
        out = set()
        for word in proposed:
            if (len(word) == self.w and len({i % self.w for i in word}) == self.w
                    and self.lane_syndrome(word) == values):
                out.add(tuple(sorted(word,key=lambda i:i%self.w)))
        return tuple(sorted(out))

    @lru_cache(maxsize=None)
    def coordinates(self,j,x):
        ordinary = list(map(int,x.to_list()))
        coeff = [sum(t*c for t,c in zip(row,ordinary)) % self.p
                 for row in self.inverses[j]]
        assert sum((z*t for z,t in zip(self.bases[j],coeff)),self.zero) == x
        g = len(self.base_powers)
        return tuple(sum((z*t for z,t in zip(self.base_powers,coeff[i:i+g])),self.zero)
                     for i in range(0,len(coeff),g))

    def decode(self,b):
        parts = [self.coordinates(j,x) for j,x in enumerate(b)]
        candidates = [self.lane_decode(tuple(row[v] for row in parts))
                      for v in range(self.m)]
        return {tuple(sorted((v+self.m*t for v,word in enumerate(chosen) for t in word),
                             key=lambda i:i%self.d))
                for chosen in product(*candidates)}


def packed(x,p):
    return sum(int(v)*p**i for i,v in enumerate(x.to_list()))


def census(n,p,f,m,d,k):
    dec = Fixture(n,p,f,m,d,k)
    ground = defaultdict(set)
    for word in product(*(range(b,2*n,d) for b in range(d))):
        ground[dec.syndrome(word)].add(word)
    positives = set(ground)
    if p**(f*k) <= 100000:
        field = [dec.K(list(row)) for row in product(range(p),repeat=f)]
        queries = product(field, repeat=k)
        scope = "all raw tuples"
    else:
        # These non-floor words supply Galois-compatible negative tests.
        extras = {dec.syndrome(())}
        extras.update(dec.syndrome((i,)) for i in range(2*n))
        extras.update(dec.syndrome(word) for word in combinations(range(2*n),2))
        for j in range(k):
            for v in range(f):
                extras.add(tuple(dec.K.gen()**v if i==j else dec.zero for i in range(k)))
        queries = positives | extras
        scope = "all occupied plus fixed negatives"
    hist = Counter()
    for b in queries:
        recovered = dec.decode(b)
        assert recovered == ground.get(b,set()), (b, recovered, ground.get(b))
        hist[len(recovered)] += 1
    assert hist[0] and sum(size*count for size,count in hist.items()) == (2*n//d)**d
    assert dec.decode(dec.syndrome(())) == ground.get(dec.syndrome(()),set())
    print(f"n={n} p={p} f={f} m={m} d={d} k={k} w={d//m} {dec.method}; "
          f"alpha={packed(dec.alpha,p)} beta={packed(dec.beta,p)}")
    print(f"  {scope}: {sum(hist.values())}; exact list-size histogram {sorted(hist.items())}")
    if max(hist)>1:
        b = min((b for b in ground if len(ground[b])==max(hist)),
                key=lambda b:tuple(packed(x,p) for x in b))
        print("  maximum example; packed syndrome",tuple(packed(x,p) for x in b),
              "two of its signed words",sorted(ground[b])[:2])
        assert dec.method=="two-symbol list"
    else:
        assert dec.method!="two-symbol list"
    dec.lane_decode.cache_clear()
    dec.coordinates.cache_clear()


if __name__ == "__main__":
    for m in [(8,5,4,4,4,1),(16,17,2,2,4,2),
              (16,3,8,4,8,4),(8,3,4,2,4,2)]:
        census(*m)
