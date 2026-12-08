"""Exact shell and two class obstructions for the degree-64 prime above 257.

Run python3 experiments/native_even_neighbor.py. Only the standard library is used.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

from oblique_overideal_descent import least_coset_numerator


def square_ideal_cosets(p):
    modulus = p * p
    root = next(r for r in range(81, modulus, p) if pow(r, 32, modulus) == modulus - 1)
    assert root == 24_496
    standard = [pow(root, -i, modulus) for i in range(32)]
    lower = least_coset_numerator(modulus, standard, [1] * 32)

    root = next(r for r in range(9, modulus, p) if pow(r, 64, modulus) == modulus - 1)
    assert root == 63_745
    other = [2] + [(pow(root, -i, modulus) + (-1)**i * pow(root, i, modulus)) % modulus
                   for i in range(1, 32)]
    upper = least_coset_numerator(modulus, other, [1] + [2] * 31)
    minima = Fraction(lower, modulus**2), Fraction(upper, modulus**2)
    assert minima == (Fraction(89_782, 66_049), Fraction(8_479_502_718, 4_362_470_401))
    return minima


def projection_cosets(p, root, n):
    modulus = 2 * p
    component = [pow(root, i, p) for i in range(n)]
    costs = Counter()
    for a, parity in product(range(p), range(2)):
        if a == parity == 0:
            continue
        digits = [(2 * a * c + parity * p) % modulus for c in component]
        numerator = sum(min(s, modulus - s)**2 for s in digits)
        costs[Fraction(numerator, modulus**2)] += 1
    assert costs == {Fraction(i, p): 128 for i in (1240, 1316, 1436, 1480)} | {Fraction(16): 1}
    return costs


def signed_four_count(p, root, n):
    values = [pow(root, i, p) for i in range(n)]
    pairs, total = Counter(), 0
    signs = list(product((-1, 1), repeat=2))
    for k in range(n):
        # Pairs in the table have their larger support index strictly below k.
        j = k - 1
        for i in range(j):
            for a, b in signs:
                pairs[(a*values[i] + b*values[j]) % p] += 1
        for ell in range(k + 1, n):
            for a, b in signs:
                total += pairs[(-a*values[k] - b*values[ell]) % p]
    return total


def main():
    p, root, n = 257, 9, 64
    assert pow(root, n, p) == p - 1
    minima = square_ideal_cosets(p)
    print(f"The {p*p-1:,} nonintegral square-ideal cosets have minima {minima[0]} "
          f"in the standard half field and {minima[1]} in the other CM half field.")
    costs = projection_cosets(p, root, n)
    print("Nonintegral projection coset minima and counts",
          [(str(q), count) for q, count in sorted(costs.items())])
    assert min(costs) > 4 and (1-root+root**2-root**22) % p == 0
    count = signed_four_count(p, root, n)
    assert count == 39_680
    print(f"Pure word 1-X+X²-X²², squared minimum 4, {count:,} words on each of two lines, "
          f"{2*count:,} vectors and {2*count//(2*n)} signed scalar orbits.")


if __name__ == "__main__":
    main()
