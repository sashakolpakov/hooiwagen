"""Exact multiplicative moment updates for a split-prime native shell.

Requires python-flint. The targeted legal roundings are deterministic test inputs;
their selection is not a simulation of independent stochastic rounding.
"""
from collections import Counter
from dataclasses import dataclass
from math import isqrt
from random import Random

from flint import fmpz_mat, fmpz_poly


def centered(x, modulus):
    x %= modulus
    return x if 2*x <= modulus else x-modulus


class Negacyclic:
    """Multiplication matrices are represented by their first columns, mod X^n+1."""
    def __init__(self,n):
        self.n = n

    def product(self, a, b):
        d = a*b
        return fmpz_poly([d[i]-d[i+self.n] for i in range(self.n)])

    def power(self, a, exponent):
        result = fmpz_poly([1])
        while exponent:
            if exponent & 1:
                result = self.product(result, a)
            exponent //= 2
            if exponent:
                a = self.product(a, a)
        return result

    def adjoint(self, a):
        return fmpz_poly([a[0]]+[-a[self.n-i] for i in range(1,self.n)])

    def trace_over_n(self, a, b):
        return a[0]*b[0] - sum(a[j]*b[self.n-j] for j in range(1,self.n))

    def psd(self, a):
        assert a == self.adjoint(a)
        if a[0] >= sum(abs(a[j]) for j in range(1,self.n)):
            return True, 'Gershgorin'
        # For symmetric D all eigenvalues are real. det(XI+D) has nonnegative
        # coefficients iff all eigenvalues of D are nonnegative.
        minus_matrix = [[-a[i-j] if i>=j else a[self.n+i-j]
                         for j in range(self.n)] for i in range(self.n)]
        cp = fmpz_mat(minus_matrix).charpoly()
        return all(c>=0 for c in cp.coeffs()), 'characteristic polynomial'

    def rayleigh_numerator(self, a, v):
        av = self.product(a, v)
        return sum(av[i]*v[i] for i in range(self.n))


def cosine_sign(h,j,n):
    residue = h*j % (2*n)
    # Deterministic tie at either zero of cos(pi*h*j/n).
    return 1 if 2*residue <= n or 2*residue >= 3*n else -1


def unit_words(n):
    for j in range(n):
        for sign in (-1,1):
            w = [0]*n
            w[j] = sign
            yield tuple(w)


def unit_price(row, modulus, width):
    # This is the full exact energy-one shell, in lexicographic physical order.
    for j in range(len(row)):
        if abs(centered(-row[j],modulus)) <= width:
            word = [0]*len(row)
            word[j] = -1
            return tuple(word)
    for j in reversed(range(len(row))):
        if abs(centered(row[j],modulus)) <= width:
            word = [0]*len(row)
            word[j] = 1
            return tuple(word)
    return None


@dataclass
class Cut:
    frequency: int
    multiplier: int
    row: tuple
    gram_num: fmpz_poly
    moment_num: fmpz_poly
    bare_gap: int


def physical_evaluation(w, powers, prime):
    return sum(int(c)*d for c,d in zip(w,powers)) % prime


def make_cut(ring, powers, prime, modulus, width, h, kappa, sign_vector, denominator, work):
    n = ring.n
    row, errors = [], []
    for j,power in enumerate(powers):
        raw = modulus*centered(kappa*power,prime)
        lower, rem = divmod(raw,prime)
        y = lower + (rem > 0 and sign_vector[j]>0)
        assert lower <= y <= lower+(rem>0)
        row.append(y)
        errors.append(prime*y-raw)
    work['candidate physical prices'] += 1
    if unit_price(row,modulus,width) is not None:
        return None
    work['empty unit bands'] += 1
    ep = fmpz_poly(errors)
    gram_num = ring.product(ep,ring.adjoint(ep))
    assert gram_num == ring.adjoint(gram_num)
    # A = gram_num/(n*p^2). This integer witness proves A is NOT <= width^2 I.
    bare_gap = int(ring.rayleigh_numerator(gram_num,sign_vector)
                   - n*prime**2*width**2*n)  # ||sign_vector||^2 = n
    if bare_gap <= 0:
        return None
    work['individually failing orbit matrices'] += 1
    moment_num = ring.power(fmpz_poly([denominator])+gram_num,n)
    return Cut(h,kappa,tuple(row),gram_num,moment_num,bare_gap)


def run():
    n,p,omega,q,B = 64,67073,1266,3072,1
    assert 2**(n//4) <= p < 2**(n//4+1)
    assert all(p % j for j in range(2,isqrt(p)+1))
    assert pow(omega,n,p)==p-1
    width = 2
    assert width**2 == 4*B and q < p
    powers = [pow(omega,j,p) for j in range(n)]
    shell = sorted(unit_words(n))
    assert len(shell)==2*n and all(physical_evaluation(w,powers,p) for w in shell)

    ring = Negacyclic(n)
    W = fmpz_poly([1])
    sum_gram = fmpz_poly([0])
    denom = 32*n*n*p*p
    denom_n = denom**n
    work = Counter()
    rng = Random(20261204)
    candidates = []
    signs = {h: fmpz_poly([cosine_sign(h,j,n) for j in range(n)]) for h in (1,3,5,7,9,11,13,15)}
    seen = set()
    for h, v in signs.items():
        # Several distinct legal rows with the same spectral direction test whether
        # the rational center really suppresses repeated incompatible cuts.
        start = len(candidates)
        while len(candidates)-start < 20:
            kappa = rng.randrange(1,p)
            if kappa in seen:
                continue
            seen.add(kappa)
            c = make_cut(ring,powers,p,q,width,h,kappa,v,denom,work)
            if c is not None:
                candidates.append(c)

    used = set()
    records = []
    while True:
        k = len(records)
        assert k < 16*((2*n-1).bit_length())
        for c in candidates:
            if c.multiplier in used:
                continue
            work['exact potential gates'] += 1
            new_trace = ring.trace_over_n(W,c.moment_num)
            if 32*new_trace > 33*W[0]*denom_n:
                work['gate rejections'] += 1
                continue
            assert ring.trace_over_n(W,c.gram_num) <= W[0]*n*p*p
            old_trace = W[0]
            growth = int(new_trace)/int(old_trace*denom_n)
            W = ring.product(W,c.moment_num)
            assert W[0] == new_trace and W == ring.adjoint(W)
            content = int(W.content())
            if content>1:
                W = fmpz_poly([v//content for v in W.coeffs()])
            work['peak weight coefficient bits'] = max(work['peak weight coefficient bits'],
                                                       max(int(v).bit_length() for v in W.coeffs()))
            sum_gram += c.gram_num
            used.add(c.multiplier)
            # Independently enumerate the physical shell on each selected input row.
            assert next((w for w in shell if abs(centered(sum(x*y for x,y in zip(c.row,w)),q))<=width),
                        None) is None
            single_ok, _ = ring.psd(fmpz_poly([width**2*n*p*p]) - c.gram_num)
            assert c.bare_gap > 0 and not single_ok
            # Check the compact Gram independently against the literal signed orbit.
            err = tuple(p*x - q*centered(c.multiplier*r,p) for x,r in zip(c.row,powers))
            column = [0]*n
            for _ in range(n):
                for j in range(n):
                    column[j] += err[j]*err[0]
                err = (-err[-1],) + err[:-1]
            assert fmpz_poly(column) == c.gram_num
            diff = fmpz_poly([(k+1)*width**2*n*p*p]) - B*sum_gram
            final_ok, method = ring.psd(diff)
            records.append((c.frequency,c.multiplier,growth,final_ok,method))
            break
        else:
            raise AssertionError('No admissible cut remaining in deterministic fixture menu')
        if records[-1][3]:
            break

    assert len(records)>1 and work['gate rejections']>0
    assert len({r[0] for r in records})>=2
    assert not any(r[3] for r in records[:-1])
    assert [r[0] for r in records] == [1]*10+[3]*6
    assert (work['candidate physical prices'],work['exact potential gates'],work['gate rejections']) == (187,78,62)
    print(f'n={n} p={p} omega={omega} auxiliary q={q}, E={B}, native 0/{len(shell)} physical words')
    print(f'{len(records)} legal cuts, each individual full-orbit PSD failed; joint PSD certified NO')
    for i,(h,kap,growth,passed,method) in enumerate(records,1):
        print(f'  {i:2d}: h={h:2d} kappa={kap:5d} trace multiplier={growth:.8f}, cumulative PSD={passed} ({method})')
    print('work',dict(work))
    print('All gates, rejections, PSD matrices, shell checks and witness inequalities used exact arithmetic.')


if __name__ == '__main__':
    run()
