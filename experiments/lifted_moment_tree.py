"""Exact native shell search with a rational upper bound on each prefix.

Run with Python 3 and python-flint. Brute-force enumeration audits the
finished fixtures. It supplies no data to the search.
"""
from functools import lru_cache
from math import comb, isqrt

from flint import fmpq, fmpz_mat

from lifted_moment_selection import carry_range, centered, reference


def central_mass_bound(moments, degree):
    """Minimum sum of P(t)^2 over the slice, subject to P(0)=1."""
    if not moments[0]:
        return fmpq(0)
    # On distinct positive support points the powers t,...,t^k have
    # Vandermonde rank min(k, support size). Lower the degree to that rank.
    for k in range(degree, 0, -1):
        tail = fmpz_mat([[moments[a+b+2] for b in range(k)] for a in range(k)])
        denominator = tail.det()
        if denominator:
            gram = fmpz_mat([[moments[a+b] for b in range(k+1)] for a in range(k+1)])
            return fmpq(gram.det(), denominator)
    return fmpq(moments[0])


class PrefixMoments:
    def __init__(self, coefficients, weights, degree):
        if degree < 1:
            raise ValueError("Positive degree is needed to separate a nonzero leaf.")
        self.coefficients = coefficients
        self.weights = weights
        self.degree = degree
        self.order = 4*degree
        self.score_norms = [sum(w*w for w in weights[i:]) for i in range(len(weights)+1)]
        self.zero = fmpz_mat(self.order+1, 1)
        self.one = fmpz_mat(self.order+1, 1)
        self.one[0, 0] = 1
        self.transitions = 0
        self.queries = 0
        self.translate = lru_cache(None)(self._translate)
        self.suffix = lru_cache(None)(self._suffix)

    def _translate(self, offset):
        return fmpz_mat([
            [comb(i, j)*offset**(i-j) if j <= i else 0 for j in range(self.order+1)]
            for i in range(self.order+1)
        ])

    def children(self, index, energy, score):
        radius = isqrt(energy)
        for digit in range(-radius, radius+1):
            remaining = energy-digit*digit
            residual = score-self.weights[index]*digit
            if residual*residual <= remaining*self.score_norms[index+1]:
                yield digit, remaining, residual

    def _suffix(self, index, energy, score):
        if score*score > energy*self.score_norms[index]:
            return self.zero
        if index == len(self.weights):
            return self.one if energy == score == 0 else self.zero
        result = self.zero
        for digit, remaining, residual in self.children(index, energy, score):
            shift = self.translate(self.coefficients[index]*digit)
            result = result + shift*self.suffix(index+1, remaining, residual)
            self.transitions += 1
        return result

    def bound(self, index, energy, score, offset):
        self.queries += 1
        raw = self.suffix(index, energy, score)
        if not raw[0, 0]:
            return fmpq(0)
        translated = self.translate(offset)*raw
        even_moments = [translated[2*j, 0] for j in range(2*self.degree+1)]
        return central_mass_bound(even_moments, self.degree)


def search_shell(transfer, prime, energy):
    coefficients, weights = transfer.coefficients, transfer.weights
    score_radius = isqrt(energy*transfer.score_norms[0])
    words = set()
    max_budget = max_breadth = 0
    root_count = total_budget = 0
    for score in range(-score_radius, score_radius+1):
        if not transfer.suffix(0, energy, score)[0, 0]:
            continue
        for carry in carry_range(coefficients, weights, energy, score, prime):
            offset = -carry*prime
            upper = transfer.bound(0, energy, score, offset)
            budget = int(upper)
            root_count += 1
            total_budget += budget
            max_budget = max(max_budget, budget)
            if upper < 1:
                continue
            layer = [((), energy, score, offset, upper)]
            for i, coefficient in enumerate(coefficients):
                following = []
                for prefix, left, residual_score, shift, parent_bound in layer:
                    subtotal = fmpq(0)
                    for digit, remaining, residual in transfer.children(i, left, residual_score):
                        next_shift = shift+coefficient*digit
                        bound = transfer.bound(i+1, remaining, residual, next_shift)
                        subtotal += bound
                        if bound >= 1:
                            following.append((prefix+(digit,), remaining, residual, next_shift, bound))
                    assert subtotal <= parent_bound
                layer = following
                assert len(layer) <= budget
                max_breadth = max(max_breadth, len(layer))
                if not layer:
                    break
            for word, remaining, residual, shift, bound in layer:
                assert (remaining, residual, shift, bound) == (0, 0, 0, 1)
                assert len(word) == len(coefficients) and sum(x*x for x in word) == energy
                assert sum(x*h for x, h in zip(word, coefficients)) == carry*prime
                words.add(word)
    print(dict(energy=energy, roots=root_count, sum_root_budgets=total_budget,
               largest_root_budget=max_budget, largest_breadth=max_breadth, words=len(words)))
    return words


def replay(n, prime, omega):
    assert n >= 2 and n & (n-1) == 0 and pow(omega, n, prime) == prime-1
    coefficients = tuple(centered(pow(omega, i, prime), prime) for i in range(n))
    transfer = PrefixMoments(coefficients, tuple(range(1, n+1)), degree=3)
    # Two distinct box words agree modulo prime by pigeonhole.
    side = 1
    while (side+1)**n <= prime:
        side += 1
    shells = {}
    for energy in range(1, n*side**2+1):
        shells[energy] = search_shell(transfer, prime, energy)
        if shells[energy]:
            break
    assert shells[energy]
    for radius, found in shells.items():
        enumerated = {w for w in reference(n, radius)
                      if sum(x*pow(omega, i, prime) for i, x in enumerate(w)) % prime == 0}
        assert found == enumerated
    print(dict(n=n, p=prime, minimum=energy, multiplicity=len(shells[energy]),
               queries=transfer.queries, digit_transitions=transfer.transitions))
    return energy, len(shells[energy])


if __name__ == "__main__":
    small = replay(4, 73, 10)
    larger = replay(16, 97, 28)
    assert small == (9, 8) and larger == (3, 64)
