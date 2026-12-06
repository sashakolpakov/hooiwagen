"""Reproduce the lifted reciprocal-feature cuts using python-flint.

Run this file with Python 3 and python-flint. The degree-four search takes only n, p, and omega.
The degree-eight examples separately audit designated score/carry slices.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from random import Random
from flint import fmpz_mod_poly_ctx, fq_default_ctx


def pivots(rows):
    """Binary echelon basis keyed by each row's highest set bit."""
    basis = {}
    for v in rows:
        while v:
            k = v.bit_length() - 1
            if k not in basis:
                basis[k] = v
                break
            v ^= basis[k]
    return basis


def reduce_row(v, basis):
    for k in sorted(basis, reverse=True):
        if v >> k & 1:
            v ^= basis[k]
    return v


def kernel(rows, width):
    """Yield a basis of masks orthogonal to all rows, assigning one free bit at a time."""
    basis = pivots(rows)
    for i in range(width):
        if i in basis:
            continue
        v = 1 << i
        for k, row in sorted(basis.items()):
            if (row & v).bit_count() & 1:
                v ^= 1 << k
        yield v


def parity(v):
    return v.bit_count() & 1


def encode(x, b, rad):
    return sum((a + rad) << (i*b) for i, a in enumerate(x))


def feature(z, terms):
    return sum(1 << j for j, m in enumerate(terms) if (z & m) == m)


def words(n, e):
    """Independent reference enumerator, never called by the selector."""
    def rec(x, r):
        if len(x) == n:
            if r == 0:
                yield x
            return
        for a in range(-isqrt(r), isqrt(r)+1):
            yield from rec(x+(a,), r-a*a)
    return rec((), e)


def binary_field():
    modulus = fmpz_mod_poly_ctx(2)([1]+[0]*31+[1]+[0]*488+[1])
    assert modulus.degree() == 521 and modulus.is_irreducible()
    return fq_default_ctx(modulus=modulus, var='z')


def centered_roots(n, p, omega):
    return [(pow(omega, i, p) + p//2) % p - p//2 for i in range(n)]


def quadratic_terms(d):
    axes = [1 << i for i in range(d)]
    return [0] + axes + [a | b for a, b in combinations(axes, 2)]


class DigitTransfers:
    """Each monomial pins local bits. The DP indexes only site, energy, and score."""

    def __init__(self, n, p, omega, bound, radius):
        self.n = n
        self.p = p
        self.radius = radius
        self.bits = (2*radius).bit_length()
        self.dimension = n*self.bits
        self.terms = quadratic_terms(self.dimension)
        self.roots = centered_roots(n, p, omega)
        self.field = binary_field()
        rng = Random(20261203)
        self.point = self.field([rng.getrandbits(1) for _ in range(521)])
        assert not self.point.is_zero()
        self.digits = range(-isqrt(bound), isqrt(bound)+1)
        self.pos = [[self.point**(d*a) for d in self.digits] for a in self.roots]
        self.neg = [[self.point**(-d*a) for d in self.digits] for a in self.roots]
        self.tail_score_norms = [sum(k*k for k in range(i+1,n+1)) for i in range(n+1)]
        self.transitions = 0
        self.tables = [self.monomial_table(m) for m in self.terms]
        self.shifts = {}

    def monomial_table(self, m):
        pinned = [(m >> (i*self.bits)) & ((1 << self.bits)-1) for i in range(self.n)]
        zero = self.field(0)
        one = self.field(1)

        @lru_cache(None)
        def table(i, energy, score):
            if i == self.n:
                return (one, one, 1) if energy == score == 0 else (zero, zero, 0)
            if score*score > energy*self.tail_score_norms[i]:
                return zero, zero, 0
            plus, minus, count = zero, zero, 0
            for k, digit in enumerate(self.digits):
                if digit*digit > energy or (digit+self.radius) & pinned[i] != pinned[i]:
                    continue
                x, y, c = table(i+1, energy-digit*digit, score-(i+1)*digit)
                plus += self.pos[i][k]*x
                minus += self.neg[i][k]*y
                count += c
                self.transitions += 1
            return plus, minus, count
        return table

    def folded_rows(self, energy, score, carry):
        if carry not in self.shifts:
            self.shifts[carry] = (self.point**(-self.p*carry), self.point**(self.p*carry))
        left, right = self.shifts[carry]
        rows = [0]*521
        augmentation = 0
        for col, table in enumerate(self.tables):
            plus, minus, count = table(0, energy, score)
            if not count:
                continue
            bit = 1 << col
            if count % 2:
                augmentation |= bit
            value = plus*left + minus*right
            for i, a in enumerate(value.polynomial().coeffs()):
                if int(a):
                    rows[i] |= bit
        return rows, augmentation


def equations_for(rows, augmentation, feature_count):
    # Feature slot zero is the constant polynomial one. Toggle that coefficient
    # to impose the affine RHS, the dot product with the augmentation.
    return [v ^ parity(v & augmentation) for v in kernel(rows, feature_count)]


def linear_closure(equations, d, terms):
    """Project quadratic equations to linear rows; multiply all affine implications by bits."""
    index = {a:i for i,a in enumerate(terms)}
    affine_limit = 1 << (d+1)
    basis = pivots(equations)
    start_rank = None
    rounds = 0
    while True:
        affine = [row for row in basis.values() if row < affine_limit]
        lin = pivots(row >> 1 for row in affine)
        if start_rank is None:
            start_rank = len(lin)
        if len(terms) == d+1 or len(lin) == d or 1 in affine:
            break
        enlarged = list(basis.values())
        for row in affine:
            for k in range(d):
                out = 0
                for j in range(d+1):
                    if row >> j & 1:
                        out ^= 1 << index[terms[j] | (1 << k)]
                enlarged.append(out)
        expanded = pivots(enlarged)
        if len(expanded) == len(basis):
            break
        basis = expanded
        rounds += 1
    return start_rank, len(lin), rounds, basis, linear_solution(affine, d)


def mask_isolator(rows, aug, terms, d, candidate_terms):
    """Find g with augmentation one and zero discrepancy for g and every g z_i."""
    index = {m:j for j,m in enumerate(terms)}
    affine_masks = [0] + [1 << i for i in range(d)]
    def tested(row,mask):
        return sum(((row >> index[a|mask]) & 1) << i for i,a in enumerate(candidate_terms))
    equations = pivots(tested(row, mask) << 1 for row in rows for mask in affine_masks)
    eq = list(equations.values()) + [(tested(aug,0) << 1) | 1]
    p = pivots(eq)
    if 0 in p:
        return None, len(equations)
    sol = 1
    for k,row in sorted(p.items()):
        if parity(sol & row):
            sol |= 1 << k
    g = sol >> 1
    return sum(parity(tested(aug,1 << i) & g)<<i for i in range(d)), len(equations)


def cubic_closure(equations, d, quadratic):
    """Multiply the available quadratic relations by bits in the Boolean ring."""
    triples = [sum(1 << j for j in t) for t in combinations(range(d), 3)]
    terms = quadratic + triples
    index = {m:j for j,m in enumerate(terms)}
    translations = [[1 << index[m | (1 << k)] for m in quadratic] for k in range(d)]
    basis = pivots(equations)
    used = set()
    for it in range(len(quadratic)+1):
        small = [row for row in basis.values() if row.bit_length() <= len(quadratic)]
        fresh = set(small) - used
        if not fresh:
            break
        used.update(fresh)
        extra = []
        for row in fresh:
            bits = []
            while row:
                bit = row & -row
                bits.append(bit.bit_length()-1)
                row ^= bit
            for transform in translations:
                new = 0
                for j in bits:
                    new ^= transform[j]
                extra.append(new)
        expanded = pivots(list(basis.values())+extra)
        affine = [v for v in expanded.values() if v.bit_length() <= d+1]
        if len(expanded) == len(basis) or linear_solution(affine,d) is not None:
            return len(pivots(v >> 1 for v in affine)), linear_solution(affine,d), it+1, len(expanded)
        basis = expanded
    affine = [v for v in basis.values() if v.bit_length() <= d+1]
    return len(pivots(v >> 1 for v in affine)), linear_solution(affine,d), it, len(basis)


def linear_solution(affine, d):
    p = pivots(affine)
    if 0 in p or len(p) != d:
        return None
    z = 1
    for k, row in sorted(p.items()):
        if parity(row & z):
            z ^= 1 << k
    return z >> 1


def replay(n, p, omega, e, score, j, rad):
    tr = DigitTransfers(n, p, omega, e, rad)
    b, d, terms = tr.bits, tr.dimension, tr.terms
    matrix, aug = tr.folded_rows(e, score, j)
    work = tr.transitions
    h = centered_roots(n, p, omega)
    # Recover the word from transferred equations before opening the reference list.
    equations = equations_for(matrix, aug, len(terms))
    *_, encoding = linear_closure(equations, d, terms)
    if encoding is None:
        _, encoding, _, _ = cubic_closure(equations, d, terms)
    assert encoding is not None
    decoded = decode(encoding, n, b, rad)
    assert sum(a*a for a in decoded) == e
    assert sum((i+1)*a for i, a in enumerate(decoded)) == score
    assert sum(a*v for a, v in zip(h, decoded)) == p*j

    # The independent list is used only to audit the already decoded word and rows.
    vecs = [x for x in words(n,e) if sum((i+1)*v for i,v in enumerate(x)) == score]
    bins = defaultdict(int)
    dataset = []
    for x in vecs:
        lift = sum(a*v for a,v in zip(h,x))-p*j
        phi = feature(encode(x,b,rad),terms)
        bins[abs(lift)] ^= phi
        dataset.append((x,phi,lift))
    target, = [x for x,_,v in dataset if v == 0]
    assert decoded == target
    assert sum(v % p == 0 for _,_,v in dataset) == 1
    check_aug = 0
    for _,phi,_ in dataset:
        check_aug ^= phi
    assert aug == check_aug
    print(f'n={n} p={p} omega={omega} e={e} score={score} j={j} population={len(dataset)} target={target} transfers={len(terms)} local_transitions={work}')
    for deg, count in [(1,d+1),(2,len(terms))]:
        mask = (1 << count)-1
        binbasis = pivots(v & mask for y,v in bins.items() if y)
        evaluated = pivots(v & mask for v in matrix)
        assert len(binbasis) == len(evaluated) and all(not reduce_row(v, binbasis) for v in evaluated.values())
        eq = equations_for(evaluated.values(),aug,count)
        initial, final, rounds, basis, recovered = linear_closure(eq, d, terms[:count])
        good = []
        startgood = []
        for x,phi,_ in dataset:
            if not reduce_row((phi ^ aug) & mask,binbasis):
                startgood.append(x)
            if all(not parity(row & phi) for row in basis.values()):
                good.append(x)
        assert target in good and set(good) == set(startgood)
        if recovered is not None:
            assert recovered == encode(target,b,rad)
        print(f'  degree={deg} features={count} signature_rank={len(evaluated)} initial_linear={initial}/{d} final_linear={final}/{d} rounds={rounds} shell_survivors={len(good)} direct_unique_bit_solution={recovered is not None}')
        if deg == 2:
            iso, iso_rank = mask_isolator(evaluated.values(), aug, terms, d, terms[:d+1])
            if iso is not None:
                assert iso == encode(target,b,rad)
            print(f'  affine multiplier mask: homogeneous_rank={iso_rank}/{d+1} recovered={iso is not None}')
        if deg == 2 and recovered is None:
            rank, z, rounds3, xlrank = cubic_closure(eq,d,terms)
            if z is not None:
                assert z == encode(target,b,rad)
            print(f'  Boolean cubic closure linear={rank}/{d}, rounds={rounds3}, Macaulay_rank={xlrank}, direct_unique_bit_solution={z is not None}')
    bound=max(abs(v) for _,_,v in dataset)
    print(f'  Uniform random-point failure bound <= {max(1,2*bound)} * 2^{len(terms)}/(2^521-1)')
    return score, j, decoded


def decode(z, n, bits, radius):
    return tuple(((z >> (bits*i)) & ((1 << bits)-1))-radius for i in range(n))


def scan(n, p, omega):
    """Complete each energy, using degree-two closure until a verified witness occurs."""
    assert pow(omega,n,p) == p-1
    side = 1
    while (side+1)**n <= p:
        side += 1
    # Two words in {0,...,side}^n have the same native residue.
    bound = n*side*side
    tr = DigitTransfers(n,p,omega,bound,isqrt(bound))
    score_squared = sum(k*k for k in range(1,n+1))
    lift_squared = sum(v*v for v in tr.roots)
    work = Counter()
    for energy in range(1,bound+1):
        score_cap = isqrt(energy*score_squared)
        carry_cap = isqrt(energy*lift_squared)//p
        found = []
        for score in range(-score_cap,score_cap+1):
            population = tr.tables[0](0,energy,score)[2]
            work['scores'] += 1
            for carry in range(-carry_cap,carry_cap+1):
                work['score_carry_pairs'] += 1
                if not population:
                    work['empty_populations'] += 1
                    continue
                matrix, aug = tr.folded_rows(energy,score,carry)
                eq = equations_for(matrix,aug,len(tr.terms))
                _, _, _, _, z = linear_closure(eq,tr.dimension,tr.terms)
                if z is None:
                    continue
                work['unique_encodings_checked'] += 1
                x = decode(z,n,tr.bits,tr.radius)
                verified = (sum(a*a for a in x) == energy
                            and sum((i+1)*a for i,a in enumerate(x)) == score
                            and sum(a*v for a,v in zip(x,tr.roots)) == p*carry)
                if verified:
                    found.append((score,carry,x))
        if found:
            print(f'Input-only n={n} p={p} omega={omega}: bound={bound}, first verified energy={energy}')
            print(f'  All verified (score,carry,word): {found}')
            print(f'  Complete scan through energy {energy}: {dict(work)}, '
                  f'local DP transitions={tr.transitions}')
            return energy, found, work
    raise AssertionError('The bounded closure search found no witness on this fixture')


def audit_minimum(n,p,omega,energy,found,require_all=False):
    roots = [pow(omega,i,p) for i in range(n)]
    minima = set()
    checked = 0
    for e in range(1,energy+1):
        for x in words(n,e):
            checked += 1
            if sum(a*v for a,v in zip(x,roots)) % p == 0:
                assert e == energy
                minima.add(x)
    discovered = {x for _,_,x in found}
    assert minima and discovered and discovered <= minima
    if require_all:
        assert discovered == minima
    print(f'  Independent reference: checked {checked} ordinary words, first shell '
          f'{energy}, {len(minima)} native minima, {len(discovered)} recovered.')


if __name__ == '__main__':
    native = (4,73,10)
    first, found, _ = scan(*native)
    audit_minimum(*native,first,found,require_all=True)
    replay(*native,9,-3,1,4)
    larger = (8, 337, 191)
    slices = [replay(*larger, 6, -7, 1, 2), replay(*larger, 6, -21, 0, 2)]
    audit_minimum(*larger, 6, slices)
    print('PASS input-only scan and independent reciprocal-feature checks')
