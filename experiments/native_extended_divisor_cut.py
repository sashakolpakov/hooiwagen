"""Price an input-derived catalogue of foreign ideal cuts in one native lattice.

Y = X^4 gives four coefficient blocks over E = Q(zeta_64). In a listed
degree-one prime of E, every nonzero block has energy at least three. We
therefore price every cut through six using pure blocks and pairs of
trinomials. An independent full native search certifies the result.

The input and energy cap were selected after finding this example in a search
over trinomial resultants. Neither the winning foreign prime nor a word is an
input to the catalogue, prices or global shell search. Standard library only.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
import json
from math import isqrt


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % j for j in range(3, isqrt(n) + 1, 2))


def catalogue(degree, bound):
    """List (ell, root) for all odd degree-one primes of norm at most bound."""
    return [(ell, root)
            for ell in range(3, bound + 1, 2)
            if (ell - 1) % (2 * degree) == 0 and is_prime(ell)
            for root in range(1, ell)
            if pow(root, degree, ell) == ell - 1]


def canonical(terms, n):
    """Signed rotation orbit of a sum of monomials, encoded modulo 2n."""
    return min(tuple(sorted((j - pin) % (2 * n) for j in terms)) for pin in terms)


def signed_blocks(powers, prime, size):
    """Signed subsets away from the pinned coordinate, with their residues."""
    signs = list(product((-1, 1), repeat=size))
    for sites in combinations(range(1, len(powers)), size):
        for sign in signs:
            digits = tuple(s*j for s, j in zip(sign, sites))
            yield sum(s*powers[j] for s, j in zip(sign, sites)) % prime, digits


def native_shells(n, prime, root):
    """Find all signed-rotation orbits through six, using only native data."""
    powers = [pow(root, j, prime) for j in range(n)]
    left = [defaultdict(list) for _ in range(3)]
    for k in range(3):
        for residue, digits in signed_blocks(powers, prime, k):
            left[k][residue].append(digits)
    orbits = defaultdict(set)
    pinned_counts = Counter()

    def record(energy, pin, digits):
        terms = (0,) * pin + tuple(abs(j) + (n if j < 0 else 0) for j in digits)
        orbits[energy].add(canonical(terms, n))
        pinned_counts[energy] += 1

    visits = 0
    # With all digits units, pin a +1 at zero, then sort the remaining sites.
    # Put the last min(3, remaining size) in the right block.
    for size in range(4):
        for residue, right in signed_blocks(powers, prime, size):
            visits += 1
            for k in (range(3) if size == 3 else (0,)):
                for prefix in left[k].get((-1 - residue) % prime, ()):
                    if prefix and right and abs(prefix[-1]) >= abs(right[0]):
                        continue
                    record(1 + k + size, 1, prefix + right)

    # With a double digit, pin +2 at zero. The remaining energy is at most two.
    for k in range(3):
        for digits in left[k].get((-2) % prime, ()):
            record(4 + k, 2, digits)
    return orbits, {
        "left_entries": sum(sum(map(len, layer.values())) for layer in left),
        "right_visits": visits,
        "pinned_counts_1_through_6": [pinned_counts[e] for e in range(1, 7)],
    }


def price_cuts(n, prime, omega, stride, cuts):
    degree = n // stride
    pure, pure_stats = native_shells(degree, prime, pow(omega, stride, prime))
    trinomials = {canonical((0, i + a*degree, j + b*degree), degree)
                  for i, j in combinations(range(1, degree), 2)
                  for a, b in product((0, 1), repeat=2)}
    native = {row: sum(pow(omega, stride*j, prime) for j in row) % prime
              for row in trinomials}
    shifts = [(j, pow(omega, j, prime)) for j in range(2*n) if j % stride]
    results = {}
    tests = 0
    selected_trinomials = 0
    for ell, root in cuts:
        # On P the four block evaluations are jointly surjective: the
        # following multiple of each X^j maps to the jth standard basis vector.
        lift = prime * pow(prime, -1, ell)
        assert lift % prime == 0 and lift % ell == 1
        words = defaultdict(set)
        for energy, rows in pure.items():
            for row in rows:
                if sum(pow(root, j, ell) for j in row) % ell == 0:
                    words[energy].add(canonical(tuple(stride*j for j in row), n))
        allowed = [row for row in trinomials
                   if sum(pow(root, j, ell) for j in row) % ell == 0]
        by_value = defaultdict(list)
        for row in allowed:
            by_value[native[row]].append(row)
        selected_trinomials += len(allowed)
        # Rotate the first block to its representative at physical slot zero.
        # The second block can take any relative shift in another slot.
        for second in allowed:
            for j, power in shifts:
                tests += 1
                for first in by_value.get(-power*native[second] % prime, ()):
                    terms = tuple(stride*i for i in first) + tuple(stride*i+j for i in second)
                    words[6].add(canonical(terms, n))
        results[(ell, root)] = words
    return results, {
        "pure_block_search": pure_stats,
        "canonical_trinomials": len(trinomials),
        "foreign_trinomial_tests": len(cuts) * len(trinomials),
        "passing_trinomials_across_cuts": selected_trinomials,
        "native_residue_probes": tests,
    }


def coefficient_word(terms, n):
    digits = [0] * n
    for j in terms:
        digits[j % n] += 1 if j < n else -1
    return digits


def dyadic_norm(digits):
    """Iterated exact norms a(Y)^2 - Y b(Y)^2 in the negacyclic power basis."""
    def square(row):
        m = len(row)
        out = [0] * m
        for i, x in enumerate(row):
            for j, y in enumerate(row):
                k = i + j
                out[k % m] += x*y if k < m else -x*y
        return out

    while len(digits) > 1:
        even, odd = square(digits[::2]), square(digits[1::2])
        times_y = [-odd[-1]] + odd[:-1]
        digits = [x-y for x, y in zip(even, times_y)]
    return abs(digits[0])


def factor_norm(value, native_prime):
    factors = Counter()
    assert value % native_prime == 0
    while value % native_prime == 0:
        factors[native_prime] += 1
        value //= native_prime
    divisor = 2
    while divisor*divisor <= value:
        while value % divisor == 0:
            factors[divisor] += 1
            value //= divisor
        divisor += 1 if divisor == 2 else 2
    if value > 1:
        factors[value] += 1
    return sorted(factors.items())


def run():
    n, prime, omega, stride = 128, 7901737729, 7763696855, 4
    assert is_prime(prime) and pow(omega, n, prime) == prime - 1
    degree = n // stride
    cuts = catalogue(degree, 2*n + 1)
    prices, price_stats = price_cuts(n, prime, omega, stride, cuts)
    global_shells, global_stats = native_shells(n, prime, omega)
    minimum = min(global_shells)
    winners = global_shells[minimum]
    retained = []
    for (ell, root), shells in prices.items():
        # Independently check every price against original words and the
        # four block congruences. Signed rotation preserves the ideal.
        for energy in range(1, 7):
            actual = set()
            for row in global_shells.get(energy, ()):
                digits = coefficient_word(row, n)
                residues = [sum(x * pow(root, j, ell) for j, x in enumerate(digits[i::stride]))
                            % ell for i in range(stride)]
                if not any(residues):
                    actual.add(row)
            assert shells.get(energy, set()) == actual
        common = shells.get(minimum, set()) & winners
        if common:
            retained.append(dict(prime=ell, lower_root=root,
                                 index_in_native=ell**stride, minimum_orbits=len(common)))
    assert minimum == 6 and len(winners) == 1
    assert retained == [dict(prime=257, lower_root=67, index_in_native=257**4,
                             minimum_orbits=1)]
    word = coefficient_word(next(iter(winners)), n)
    assert sum(x*x for x in word) == minimum
    assert sum(x * pow(omega, j, prime) for j, x in enumerate(word)) % prime == 0
    absolute_norm = dyadic_norm(word)
    factors = factor_norm(absolute_norm, prime)
    isolated = [ell for ell, multiplicity in factors
                if ell != prime and multiplicity == 1 and (ell - 1) % (2*n) == 0]
    assert len(isolated) == 3
    return {
        "degree": n, "native_prime": prime, "native_root": omega,
        "lower_degree": degree, "norm_cap": 2*n + 1,
        "candidate_counts_by_prime": dict(Counter(ell for ell, _ in cuts)),
        "priced_cuts": len(cuts), "price_work": price_stats, "global_check": global_stats,
        "minimum": minimum, "signed_rotation_orbits": len(winners),
        "word": [(i, x) for i, x in enumerate(word) if x],
        "cuts_attaining_minimum": len(retained), "retained": retained,
        "absolute_norm": absolute_norm, "norm_factors": factors,
        "isolated_completely_split_foreign_primes": isolated,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
