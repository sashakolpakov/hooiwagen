"""Compare exact whole-graph and rotated monomial minima for canonical native lifts.

Run with python3 experiments/native_digit_slopes.py. The independent full graph
enumeration for the printed fixture uses SymPy and PARI/GP via coupled_digits.
"""
from fractions import Fraction
from math import gcd

from coupled_digits import evaluate, graph_shell, multiply, norm, short_source


def shortest_planar(slope, modulus):
    """Gauss-reduce the full lattice of pairs v = slope*u (mod modulus)."""
    first, second = (1, slope % modulus), (0, modulus)
    while True:
        if norm(second) < norm(first):
            first, second = second, first
        dot = sum(x*y for x, y in zip(first, second))
        if 2*abs(dot) <= norm(first):
            break
        quotient = (2*dot + norm(first)) // (2*norm(first))
        second = tuple(y - quotient*x for x, y in zip(first, second))
    assert abs(first[0]*second[1] - first[1]*second[0]) == modulus
    assert (first[1] - slope*first[0]) % modulus == 0
    return first


def canonical_graph(n, p, omega, b, bound):
    """Build the degree-one input check and its coefficient-rounded graph."""
    modulus = (b**n + 1)//2
    centered = [pow(omega, -i, p) for i in range(n)]
    check = tuple(Fraction(v-p if 2*v > p else v, p) for v in centered)
    generator = ((b+1)//2,) + ((b-1)//2,)*(n-1)
    raw = multiply(generator, check)
    rounded = tuple(round(entry) for entry in raw)
    error = tuple(a-b for a, b in zip(rounded, raw))
    offset = 16*n*(bound+2)
    value = evaluate(rounded, b)
    while gcd(value+offset, modulus) != 1:
        offset += 1
    slope = (value+offset) % modulus

    # The mixed-source separation needed for injectivity is verified in main.
    threshold = Fraction((1+offset**2)*(2*bound+1), 2)
    inverse_bound_squared = 4*(1+offset+n)**2*threshold / (b-1)**2
    assert inverse_bound_squared**n * p**2 < 1
    assert (bound+2)*(2*offset*n+n*n) < Fraction(1+offset**2, 4)
    return slope, offset, error


def main():
    n, bound, k = 8, 8, 16
    b = 3**k
    modulus = (b**n+1)//2
    primes = (17, 97, 113)
    assert (2*(n+2*k*n))**n * max(primes)**2 < (b-1)**n
    seen = set()
    for p in primes:
        roots = [omega for omega in range(1, p) if pow(omega, n, p) == p-1]
        assert len(roots) == n
        for omega in roots:
            slope, offset, error = canonical_graph(n, p, omega, b, bound)
            assert slope not in seen
            seen.add(slope)
            if (p, omega) != (113, 35):
                continue

            native_min, native_words = short_source(n, p, omega, bound)
            images = set()
            for x in native_words:
                row = tuple(offset*xi+ei for xi, ei in zip(x, multiply(error, x)))
                assert all(y.denominator == 1 for y in row)
                images.add(x + tuple(map(int, row)))
            cap = min(map(norm, images))
            energy, shell = graph_shell(n, b, modulus, slope, cap)
            assert shell == {word for word in images if norm(word) == cap}
            monomials = [shortest_planar(slope*pow(b, j, modulus), modulus)
                         for j in range(n)]
            mono_energy = min(map(norm, monomials))
            assert energy < mono_energy
            print(f'n={n}, b={b}, p={p}, omega={omega}, native min²={native_min}')
            print(f'graph min²={energy}, attaining words={len(shell)}, '
                  f'best rotated monomial min²={mono_energy}')
    print(f'{len(seen)} distinct public multipliers across {len(primes)} primes; '
          f'common modulus has {modulus.bit_length()} bits')


if __name__ == '__main__':
    main()
