"""Exact finite checks for matching two marked projections of an affine cube."""

from fractions import Fraction
from itertools import product
from math import isqrt, lcm, prod

from sympy import Matrix, Rational, eye, zeros


def cube_data(clauses):
    sites = [0, 1, 3]  # distinct ordered nonzero differences
    taps = {}
    for j, signs in enumerate(clauses):
        for i, sign in enumerate(signs):
            taps[3 + 7*j - sites[i]] = sign
    support = sorted({k + a for k in taps for a in sites})
    n = 1 << max(support).bit_length()
    shift = zeros(n)
    for i in range(n-1):
        shift[i+1, i] = 1
    shift[0, n-1] = -1
    H = sum((sign*shift**k for k, sign in taps.items()), zeros(n))
    return sites, support, shift, H


def graph_replay():
    sites, support, shift, H = cube_data([(1, 1, 1)])
    n = H.rows
    h = len(sites) + len(support)
    cap = Rational(h, 8)
    A = (-H).row_join(eye(n))
    Q = 2*(isqrt(16*n)//2 + 1)
    d = Q*Q + 1
    assert d > 16*n
    g = Q*eye(n) + shift**(n//2)
    G = Matrix.diag(g, g)
    B = eye(2*n) + d*A.T*A
    pure_plus = G.T.col_join(G*B)
    pure_minus = (-G.T*B).col_join(G)
    assert pure_plus.T*pure_minus == zeros(2*n)
    inverse_gram = (eye(2*n) + B*B).inv()
    assert pure_plus.T*pure_plus == pure_minus.T*pure_minus == d*(eye(2*n)+B*B)
    active = sites + [n+j for j in support]
    matrix = inverse_gram.extract(active, active)
    denominator = lcm(*(int(x.q) for x in matrix))
    numerators = [[int(denominator*matrix[i, j]) for j in range(h)]
                  for i in range(h)]
    winners, misses = [], []
    for signs in product((-1, 1), repeat=h):
        twice_z = zeros(2*n, 1)
        for i, sign in zip(active, signs):
            twice_z[i] = sign
        value = sum(signs[i]*signs[j]*numerators[i][j]
                    for i in range(h) for j in range(h))
        left = Rational(value, 4*denominator)
        right = Rational(h, 4) - left
        assert left <= cap
        zero_row = A*twice_z == zeros(n, 1)
        assert (right <= cap) == zero_row
        if zero_row:
            winners.append(twice_z/2)
        else:
            assert right-cap >= Rational(1, 40)
            if len(misses) < 4:
                misses.append(twice_z/2)
    assert len(winners) == 6
    shift_plus = Matrix([(-1)**j*(j+2) for j in range(2*n)])
    shift_minus = Matrix([3*j-5 for j in range(2*n)])
    perturbation = pure_plus*shift_plus + pure_minus*shift_minus
    for z in winners + misses:
        original = z.col_join(zeros(2*n, 1))
        rep = original + perturbation
        recovered = []
        for basis in [pure_plus, pure_minus]:
            coords = inverse_gram*basis.T*rep/d
            recovered.append(basis*(coords - coords.applyfunc(round)))
        assert recovered[0]+recovered[1] == original
        assert all(u.dot(u) <= cap for u in recovered) == (z in winners)
    print(f"Degree {n}: checked all {2**h} nearest cube words;"
          f" {len(winners)} matched, {len(winners)+len(misses)} shifted classes decoded.")
    clauses = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
    sites, support, _, H = cube_data(clauses)
    for signs in product((-1, 1), repeat=3):
        twice_x = zeros(H.rows, 1)
        for i, sign in zip(sites, signs):
            twice_x[i] = sign
        image = H*twice_x
        assert all(abs(image[j]) in (1, 3) for j in support)
        assert sum(abs(image[j]) == 3 for j in support) == 1
    print(f"Degree {H.rows}: all eight x assignments require one y coefficient of size 3/2.")


def diagonal_replay():
    lines = [{i, (i+1) % 7, (i+3) % 7} for i in range(7)]
    primes = [17, 19, 23, 29, 31, 37, 41]
    for clauses in [lines[:-1], lines]:
        weights = [sum((Fraction(1, p) for clause, p in zip(clauses, primes)
                        if i in clause), start=Fraction(0))
                   for i in range(7)]
        weights += [Fraction(1, p) for p in primes[:len(clauses)]]
        denominator = prod(primes[:len(clauses)])
        charges = [int(w*denominator) for w in weights]
        for w in weights:
            deficit = w.denominator**2 - 4*w.numerator**2
            pads = [Fraction(1 << (j//2), 2*w.denominator)
                    for j in range(deficit.bit_length()) if deficit >> j & 1
                    for _ in range(1+(j % 2))]
            assert max(pads, default=0) < Fraction(1, 2)
            assert w*w + sum(v*v for v in pads) == Fraction(1, 4)
        hits = 0
        for signs in product((-1, 1), repeat=len(weights)):
            equal_caps = sum(x*y for x, y in zip(signs, charges)) == 0
            satisfies = all(sum(signs[i] for i in edge)+signs[7+j] == 0
                            for j, edge in enumerate(clauses))
            assert equal_caps == satisfies
            hits += int(equal_caps)
        assert (hits > 0) == (len(clauses) == 6)
        print(f"Fixed diagonal cut: {len(clauses)} Fano clauses, {hits}"
              f" matching sign assignments out of {2**len(weights)}.")


if __name__ == "__main__":
    graph_replay()
    diagonal_replay()
