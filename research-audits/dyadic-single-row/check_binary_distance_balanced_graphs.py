"""Exact finite checks of the binary distance and two-sided graph search."""
from collections import defaultdict
from math import isqrt


def integer_ball(n, budget):
    if n == 0:
        yield ()
        return
    bound = isqrt(budget)
    for first in range(-bound, bound + 1):
        for tail in integer_ball(n - 1, budget - first * first):
            yield (first,) + tail


def energy(word):
    return sum(x * x for x in word)


def multiply_sparse(word, polynomial, modulus):
    """Multiply by a sparse negacyclic polynomial in coefficient order."""
    n = len(word)
    out = [0] * n
    for shift, coeff in polynomial.items():
        for j, value in enumerate(word):
            wraps, site = divmod(shift + j, n)
            out[site] += (-1 if wraps % 2 else 1) * coeff * value
    return tuple(x % modulus for x in out)


def residues(word, k):
    return tuple(x % k for x in word)


def difference_test(support, n):
    differences = [(i - j) % n for i in support for j in support if i != j]
    return len(set(differences)) == len(differences)


def complete_small_test():
    n, k = 8, 2
    support = {0: 1, 1: 1, 3: 1}
    assert difference_test(support, n)
    residues_to_partner = {}
    inverse = {}
    for mask in range(1 << n):
        word = tuple((mask >> j) & 1 for j in range(n))
        partner = multiply_sparse(word, support, k)
        residues_to_partner[word] = partner
        inverse[partner] = word
    assert len(inverse) == (1 << n)
    binary_weights = [(sum(x), sum(y)) for x, y in residues_to_partner.items() if any(x)]
    assert all(v >= w * (4 - w) for w, v in binary_weights)
    assert min(w + v for w, v in binary_weights) == 4

    budget = k * k
    ball = list(integer_ball(n, budget))
    fibers = defaultdict(list)
    for word in ball:
        fibers[residues(word, k)].append(word)
    exhaustive = {(x, y) for x in ball
                  for y in fibers[residues_to_partner[residues(x, k)]]
                  if energy(x) + energy(y) <= budget}

    found = set()
    for reverse, lookup in [(False, residues_to_partner), (True, inverse)]:
        for x in integer_ball(n, budget - len(support)):
            center = tuple((r + k // 2) % k - k // 2 for r in lookup[residues(x, k)])
            for correction in ball:  # Here the correction bound 4 equals budget.
                y = tuple(b + k * c for b, c in zip(center, correction))
                if energy(x) + energy(y) <= budget:
                    found.add((y, x) if reverse else (x, y))
    assert found == exhaustive
    mu = min(energy(x) + energy(y) for x, y in found if any(x) or any(y))
    pure = sum((any(x) != any(y)) for x, y in found)
    assert pure == 4 * n
    print(f"n={n}  k={k}  exact ball={len(found)}  minimum={mu}  pure={pure}  mixed={len(found)-pure-1}")


def support_family(p, m):
    n = 1 << (128 * p * p).bit_length()
    support = [16 * (2 * p * i + (i * i) % p) + (i + 1 if i < 2 else 0)
               for i in range(m)]
    assert len(set(support)) == m
    assert difference_test(support, n)
    # Reduction modulo pi^8 in characteristic two equals reduction modulo X^8+1.
    bits = [0] * 8
    for j in support:
        bits[j % 8] ^= 1
    norm = list(multiply_sparse(bits, {(-j) % 8: x for j, x in enumerate(bits)}, 2))
    norm[0] ^= 1
    # Multiplication by X^2 converts 1+h*bar(h) to 1+X^4 = (1+X)^4.
    assert multiply_sparse(norm, {2: 1}, 2) == (1, 0, 0, 0, 1, 0, 0, 0)
    return n, support


def check_lifts():
    k, p = 4, 19
    m = k * k - 3
    n, support = support_family(p, m)
    signed_lift = {site: (-1) ** j for j, site in enumerate(support)}
    unused_site = next(j for j in range(n) if j not in signed_lift)
    changed_lift = dict(signed_lift)
    changed_lift[unused_site] = 2
    for poly, expected in [(signed_lift, 14), (changed_lift, 16)]:
        binary = {i for i, value in poly.items() if value % 2}
        assert binary == set(support)
        centered_energy = sum(min(r % k, (-r) % k) ** 2 for r in poly.values())
        # Only signed monomials in arm one can attain the binary lower bound.
        assert min(k * k, 1 + centered_energy) == expected
        print(f"n={n}  k={k}  m={m}  binary lower bound={m+1}  certified minimum={expected}")


def check_delayed_digit():
    modulus, d, p = 4, 2, 19
    m = modulus * modulus - 5
    n, support = support_family(p, m)
    sites = set(support)
    t = [int(j in sites) for j in range(n)]
    z = [1] + [0] * (n - 1)
    x = tuple(a - d * b for a, b in zip(t, z))
    y = tuple(a + d * b for a, b in zip(t, z))
    # Write the original graph as (P^{-1}-d)(y-x)/D = x mod M.
    # The multiplier P^{-1}-d is a unit at 2, so this tests its full congruence.
    sparse = {j: 1 for j in support}
    sparse[0] = sparse.get(0, 0) - d
    assert all((b-a) % (2*d) == 0 for a, b in zip(x, y))
    divided = tuple((b-a) // (2*d) for a, b in zip(x, y))
    assert multiply_sparse(divided, sparse, modulus) == residues(x, modulus)
    assert energy(x) + energy(y) == 2 * (m + d * d) < 2 * modulus**2
    print(f"n={n}  delayed modulus={2*d*modulus}  certified minimum={energy(x)+energy(y)}")


if __name__ == "__main__":
    complete_small_test()
    check_lifts()
    check_delayed_digit()
