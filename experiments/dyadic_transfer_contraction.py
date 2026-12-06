"""Exact det/adj + binary-token replay in (Z/2^a)[E][finite abelian G].

The clock variable X extracts A^m from adj(I-XA)/det(I-XA).
E is an ordinary NONNEGATIVE energy degree, truncated at the requested cap;
G may include the native residue group Z/p. Tiny determinants are expanded
by permutations here; no claim that expanded determinants always stay small.
The scalar inverse is enumerated by binary tokens, not by paths or p-table.
Odd factorial units use O(2^a) precomputation and O(log m)-depth recursion;
no integer factorial of size m is constructed.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import permutations
from math import comb
from random import Random
from time import perf_counter


class Ring:
    def __init__(self, a, groups, clock, energy):
        self.a, self.q, self.groups = a, 1 << a, tuple(groups)
        self.clock, self.energy = clock, energy
        self.zero_group = (0,)*len(groups)
        self.one = {(0, 0)+self.zero_group: 1}

    def monomial(self, c, clock=0, energy=0, group=None):
        group = self.zero_group if group is None else group
        key = (clock, energy)+tuple(v % d for v, d in zip(group, self.groups))
        return {key: c % self.q} if c % self.q else {}

    def add(self, p, r):
        out = dict(p)
        for key, value in r.items():
            out[key] = (out.get(key, 0)+value) % self.q
            if not out[key]: del out[key]
        return out

    def scale(self, p, c):
        return {key: value*c % self.q for key, value in p.items()
                if value*c % self.q}

    def mul(self, p, r):
        out = {}
        for x, c in p.items():
            for y, d in r.items():
                clock, energy = x[0]+y[0], x[1]+y[1]
                if clock > self.clock or energy > self.energy: continue
                key = (clock, energy)+tuple((u+v) % mod for u, v, mod
                                           in zip(x[2:], y[2:], self.groups))
                out[key] = (out.get(key, 0)+c*d) % self.q
                if not out[key]: del out[key]
        return out

    def determinant(self, matrix):
        n, out = len(matrix), {}
        for order in permutations(range(n)):
            term = self.one
            for i, j in enumerate(order): term = self.mul(term, matrix[i][j])
            inversions = sum(order[i] > order[j] for i in range(n) for j in range(i+1,n))
            out = self.add(out, self.scale(term, (-1)**inversions))
        return out

    def adjugate(self, matrix):
        n = len(matrix)
        return [[self.scale(self.determinant([[matrix[r][c] for c in range(n) if c != i]
                                             for r in range(n) if r != j]), (-1)**(i+j))
                 for j in range(n)] for i in range(n)]

    def matmul(self, a, b):
        return [[self.sum(self.mul(a[i][k], b[k][j]) for k in range(len(b)))
                 for j in range(len(b[0]))] for i in range(len(a))]

    def sum(self, polys):
        out = {}
        for poly in polys: out = self.add(out, poly)
        return out


class BinaryInverse:
    """Coefficient of (1-F)^-1, with F having positive clock degree.

    Counts n_i are represented by distinct tokens (i,2^j). The multinomial
    2-adic valuation is sum popcount(n_i)-popcount(sum n_i). A partial token
    selection can only increase this carry count, so reaching a carries
    is a rigorous prune. An extra even coefficient may annihilate a term.
    At most a-1+bit_length(m) tokens can survive. The enumeration cost is
    governed by the EXPANDED scalar support of F; it need not be small.
    """
    def __init__(self, ring, f):
        self.r, self.terms = ring, tuple(sorted(f.items()))
        assert all(key[0] > 0 for key, _ in self.terms)
        q = ring.q
        self.odd_prefix = [1]*q
        for j in range(1, q):
            self.odd_prefix[j] = self.odd_prefix[j-1]*(j if j & 1 else 1) % q
        self.odd_period = self.odd_prefix[-1]
        self.visits = self.leaves = self.nonzero = self.carry_prunes = 0

    @lru_cache(None)
    def unit_factorial(self, n):
        if not n: return 1
        q = self.r.q
        odd = pow(self.odd_period, n//q, q)*self.odd_prefix[n % q] % q
        return odd*self.unit_factorial(n//2) % q

    def multinomial(self, counts):
        n, q = sum(counts), self.r.q
        valuation = sum(c.bit_count() for c in counts)-n.bit_count()
        if valuation >= self.r.a: return 0
        unit = self.unit_factorial(n)
        for c in counts: unit = unit*pow(self.unit_factorial(c), -1, q) % q
        return (unit << valuation) % q

    @lru_cache(None)
    def slice(self, clock, energy):
        if clock < 0 or energy < 0: return {}
        if clock == 0: return {self.r.zero_group: 1} if energy == 0 else {}
        pool = []
        for i, (key, coefficient) in enumerate(self.terms):
            bit = 1
            while bit*key[0] <= clock:
                if bit*key[1] <= energy:
                    group = tuple(bit*v % mod for v, mod in zip(key[2:], self.r.groups))
                    pool.append((bit*key[0], bit*key[1], i, bit, group))
                bit *= 2
        pool.sort()
        counts, out = [0]*len(self.terms), {}

        def visit(start, time, spent, n, used, group):
            self.visits += 1
            if time == clock:
                if spent != energy: return
                self.leaves += 1
                value = self.multinomial(counts)
                for count, (_, c) in zip(counts, self.terms):
                    value = value*pow(c, count, self.r.q) % self.r.q
                if value:
                    self.nonzero += 1
                    out[group] = (out.get(group, 0)+value) % self.r.q
                    if not out[group]: del out[group]
                return
            for pos in range(start, len(pool)):
                dt, de, i, bit, shift = pool[pos]
                if time+dt > clock: break
                if spent+de > energy: continue
                new_n, new_used = n+bit, used+1
                if new_used-new_n.bit_count() >= self.r.a:
                    self.carry_prunes += 1
                    continue
                counts[i] += bit
                visit(pos+1, time+dt, spent+de, new_n, new_used,
                      tuple((x+y) % mod for x, y, mod in zip(group, shift, self.r.groups)))
                counts[i] -= bit
        visit(0, 0, 0, 0, 0, self.r.zero_group)
        return out


def absolute_paths(entries, power, cap, row, column):
    """Number of signed monomial contributions before coalescing/cancellation."""
    n = len(entries)
    dp = [[0]*(cap+1) for _ in range(n)]; dp[row][0] = 1
    for _ in range(power):
        new = [[0]*(cap+1) for _ in range(n)]
        for i in range(n):
            for j in range(n):
                for weight, energy, _ in entries[i][j]:
                    for old in range(cap-energy+1):
                        new[j][old+energy] += dp[i][old]*abs(weight)
        dp = new
    return dp[column][cap]


def check(name, entries, a, groups, power, cap):
    started = perf_counter(); n = len(entries)
    ring = Ring(a, groups, power, cap)
    matrix = [[ring.sum(ring.monomial(w, energy=e, group=g) for w,e,g in terms)
               for terms in row] for row in entries]
    identity = [[ring.one if i == j else {} for j in range(n)] for i in range(n)]
    direct, peak = identity, n
    for _ in range(power):
        direct = ring.matmul(direct, matrix)
        peak = max(peak, sum(len(p) for row in direct for p in row))
    clock = ring.monomial(1, clock=1)
    resolvent = [[ring.add(identity[i][j], ring.scale(ring.mul(clock,matrix[i][j]),-1))
                  for j in range(n)] for i in range(n)]
    det, adj = ring.determinant(resolvent), ring.adjugate(resolvent)
    f = ring.add(ring.one, ring.scale(det,-1))
    inverse = BinaryInverse(ring, f)
    comparisons = 0
    for i in range(n):
        for j in range(n):
            for energy in range(cap+1):
                actual = {}
                for key, coefficient in adj[i][j].items():
                    for g, value in inverse.slice(power-key[0], energy-key[1]).items():
                        out = tuple((x+y) % mod for x,y,mod in zip(key[2:],g,groups))
                        actual[out] = (actual.get(out,0)+coefficient*value) % ring.q
                        if not actual[out]: del actual[out]
                expected = {key[2:]: value for key,value in direct[i][j].items()
                            if key[:2] == (0,energy)}
                assert actual == expected, (name,i,j,energy,actual,expected)
                comparisons += 1
    paths = absolute_paths(entries,power,cap,0,n-1)
    print(f'PASS {name}: modulus={ring.q}, G={groups}, matrix={n}, m={power}, B={cap}; '
          f'{comparisons} full group-slice comparisons')
    print(f'  expanded |weight|-paths[0,{n-1},B]={paths}; direct peak terms={peak}; '
          f'det scalar terms={len(f)}; token visits/leaves/nonzero='
          f'{inverse.visits}/{inverse.leaves}/{inverse.nonzero}; '
          f'carry prunes={inverse.carry_prunes}; seconds={perf_counter()-started:.3f}')
    return inverse


if __name__ == '__main__':
    # Signed weights, two group coordinates, cancellation, off-diagonal adjugates.
    check('signed 2x2', [[[(1,0,(0,0)),(-1,1,(1,1))],[(1,0,(2,0))]],
                         [[(-1,1,(0,1))],[(1,0,(0,0)),(2,1,(1,0))]]],
          3,(5,2),5,2)
    check('3x3 cofactors', [[[(1,0,(0,))],[(1,1,(1,))],[]],
                            [[],[(-1,0,(0,))],[(1,1,(2,))]],
                            [[(1,1,(1,))],[],[(1,0,(0,))]]],
          2,(3,),7,2)
    big = check('long low-energy power', [[[(1,0,(0,0)),(-1,0,(1,1)),(1,1,(-1,2))]]],
                4,(7,4),97,2)
    # Verify 2-adic factorial arithmetic independently, not with a second token DP.
    rng = Random(19)
    for _ in range(100):
        counts = [rng.randrange(9) for _ in range(rng.randrange(1,6))]
        exact, sofar = 1, 0
        for c in counts:
            exact *= comb(sofar+c,c); sofar += c
        assert big.multinomial(counts) == exact % big.r.q
    for count in (1, 2, 3):
        counts = [1 << 40, count]
        assert big.multinomial(counts) == comb(sum(counts), count) % big.r.q
    print('PASS 100 small and 3 forty-bit-count multinomial-mod-2^a checks')


def root_power_point_mod_four(degree, prime, root, power_log, target):
    """One coefficient of the signed-root sum to the power 2**power_log."""
    assert power_log >= 1
    roots = {pow(root, i, prime) for i in range(2 * degree)}
    assert len(roots) == 2 * degree and pow(root, degree, prime) == prime - 1
    scaled = (target * pow(pow(2, power_log - 1, prime), -1, prime)) % prime
    equal = int(scaled * pow(2, -1, prime) % prime in roots)
    ordered = sum((scaled - x) % prime in roots for x in roots)
    # The all-equal allocation contributes 1. Distinct half allocations
    # contribute 2 per unordered pair. Their sum is the ordered count.
    assert (ordered - equal) % 2 == 0
    return (equal + 2 * ((ordered - equal) // 2)) % 4


if __name__ == '__main__':
    small_n, small_p, small_root = 8, 97, 8
    base = {pow(small_root, i, small_p): 1 for i in range(2 * small_n)}
    direct = base
    checks = 0
    for j in range(1, 7):
        squared = defaultdict(int)
        for x, a in direct.items():
            for y, b in direct.items():
                squared[(x + y) % small_p] += a * b
        direct = {s: c % 4 for s, c in squared.items() if c % 4}
        for target in range(small_p):
            expected = direct.get(target, 0)
            assert root_power_point_mod_four(small_n, small_p, small_root, j, target) == expected
            checks += 1
    n128, p128, w128 = 128, 4294968833, 3579871529
    targets = (0, 1, 64, 32 * (1 + w128) % p128)
    residues = [root_power_point_mod_four(n128, p128, w128, 6, target)
                for target in targets]
    print(f'PASS {checks} native mod-4 point checks against direct squaring')
    print(f'native degree 128, power 64, targets={targets}, coefficients mod 4={residues}')
