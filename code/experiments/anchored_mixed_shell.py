"""Exact degree-512 replay for ANCHORED_MIXED_SHELL.md. Run with Python 3."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt


N, M, P, ROOT = 512, 256, 12289, 49
WEIGHT = 256


def check_split_and_polarization():
    assert all(P % j for j in range(2, isqrt(P) + 1))
    assert (P - 1) % (2 * N) == 0 and pow(ROOT, N, P) == P - 1
    roots = {pow(ROOT, 2 * i + 1, P) for i in range(N)}
    assert len(roots) == N and all(pow(z, N, P) == P - 1 for z in roots)
    below = {z * z % P for z in roots}
    assert len(below) == M and all(pow(y, M, P) == P - 1 for y in below)

    for z in roots:
        inv = pow(z, -1, P)
        alpha = WEIGHT + z*z + inv*inv + 2*(z + inv)
        assert alpha % P and (1-z) % P

    conjugate = pow(ROOT, -1, P)
    assert len({ROOT, -ROOT % P, conjugate, -conjugate % P}) == 4
    # The valuation of alpha I bar(I) now comes only from P^-1 and bar(P)^-1.
    ideal = {z: -int(z == ROOT) for z in roots}
    polar = {z: ideal[z] + ideal[pow(z, -1, P)] for z in roots}
    assert (polar[ROOT], polar[-ROOT % P]) == (-1, 0)
    assert {z for z in roots if z*z % P == ROOT*ROOT % P} == {ROOT, -ROOT % P}
    # In the overideal E, both primes have exponent -1. In I only P does.
    overindex = P ** sum(ideal[z] - min(ideal[z], ideal[-z % P]) for z in roots)
    assert overindex == P
    return len(roots), len(below), overindex


def fractional_norm_minimum(degree, root):
    """Enumerate all nonzero cosets of the inverse evaluation prime modulo R."""
    # (X-root) v=0 mod p forces v_i=root^(-i) v_0. Conversely these
    # coefficients also satisfy the negacyclic wrap, since root^degree=-1.
    inv = pow(root, -1, P)
    generator = [pow(inv, i, P) for i in range(degree)]
    assert (-generator[-1] - root*generator[0]) % P == 0
    assert all((generator[i-1] - root*generator[i]) % P == 0
               for i in range(1, degree))
    centered_square = [min(i, P-i)**2 for i in range(P)]
    least = min(sum(centered_square[c*v % P] for v in generator)
                for c in range(1, P))
    return Fraction(least, P*P)


def two_unit_energy(degree, weights, i, j, si, sj):
    """Evaluate a trace metric on si*X^i+sj*X^j for 0 <= i < j < degree."""
    lag = j-i
    # The coefficient at degree-lag has the opposite sign after wrapping.
    coefficient = weights.get(lag, 0) - weights.get(degree-lag, 0)
    return 2*WEIGHT + 2*si*sj*coefficient


def integral_shell(degree, weights):
    histogram = Counter()
    for i, j in combinations(range(degree), 2):
        for si, sj in product((-1, 1), repeat=2):
            # Evaluation at X=1 modulo 2 tests divisibility by 1-X.
            assert (si + sj) % 2 == 0
            histogram[two_unit_energy(degree, weights, i, j, si, sj)] += 1
    assert sum(histogram.values()) == 2*degree*(degree-1)
    return histogram


def direct_trace(degree, word, weights):
    """Take the constant coefficient of alpha*f*bar(f) before reduction."""
    alpha = {0: WEIGHT, **weights, **{-j: v for j, v in weights.items()}}
    total = 0
    for i, u in word.items():
        for j, v in word.items():
            for shift, a in alpha.items():
                blocks, pos = divmod(shift+i-j, degree)
                if pos == 0:
                    total += (-1 if blocks % 2 else 1)*a*u*v
    return total


def check_frame_and_comparison():
    d, h = WEIGHT, 2*WEIGHT-2
    ell = Fraction(WEIGHT-2, WEIGHT)
    gamma = 1 - Fraction(4, WEIGHT-2)
    cutoff = Fraction(17, 16)
    rho = Fraction(h, d)
    assert 1 < cutoff <= rho < 2
    left = M*(cutoff+1-rho)**2
    right = 4*ell*cutoff
    assert left < right

    # For the lower frame Q-(M_weight-2)I is multiplication by
    # (1+eta)(1+eta^-1), a norm square. Verify the original comparison
    # as a second Laurent-polynomial identity in the upper variable.
    for j in range(-2, 3):
        avg = WEIGHT*int(j == 0) + int(abs(j) == 2)
        original = avg + 2*int(abs(j) == 1)
        square1 = 2*int(j == 0) + int(abs(j) == 1)
        square2 = 2*int(j == 0) + int(abs(j) == 2)
        assert avg - (WEIGHT-2)*int(j == 0) == square2
        assert original-gamma*avg == 2*square1 + (1-gamma)*square2
    return h, left, right, gamma*(1+cutoff)*d


def main():
    assert N == 2*M
    split, lower_split, overindex = check_split_and_polarization()
    lower_fractional = fractional_norm_minimum(M, ROOT*ROOT % P)
    upper_fractional = fractional_norm_minimum(N, ROOT)
    # The orbit bound independently gives m/(4 log2 p)>4, since p<2^16.
    assert P < 2**(M//16) and lower_fractional > 4
    assert upper_fractional > 4
    lower_shell = integral_shell(M, {1: 1})
    upper_shell = integral_shell(N, {1: 2, 2: 1})
    h, left, right, mixed_floor = check_frame_and_comparison()
    assert min(lower_shell) == h == two_unit_energy(M, {1: 1}, 0, 1, 1, -1)
    assert min(4*(WEIGHT-2), lower_fractional*(WEIGHT-2)) > h

    # The anchor 1-i is fixed by sigma and belongs to (1-zeta)R.
    assert (N//2) % 2 == 0
    candidates = Counter()
    for j in range(2*M):
        exponent = 2*j + 1
        wrapped, position = divmod(exponent, N)
        sign = (-1)**wrapped
        assert (1+sign) % 2 == 0 and position % 2 == 1
        energy = direct_trace(N, {0: 1, position: sign}, {1: 2, 2: 1})
        assert energy == two_unit_energy(N, {1: 2, 2: 1}, 0, position, 1, sign)
        candidates[energy] += 1
    winner = two_unit_energy(N, {1: 2, 2: 1}, 0, 1, 1, -1)
    assert winner == min(candidates) == min(upper_shell) == 508
    assert winner < min(h, mixed_floor)
    # Independent direct check on I: integral words lie in (1-zeta)R,
    # and I is contained in P^-1. The full metric has eigenvalues >= M_weight-6.
    assert min(4*(WEIGHT-6), upper_fractional*(WEIGHT-6)) > winner
    print(f"Split primes above p: {split} upper, {lower_split} lower; [E:I]={overindex}.")
    print("Polar valuations at P and sigma(P) are (-1,0).")
    print(f"Least fractional squared coefficient norms: lower {lower_fractional}, "
          f"upper {upper_fractional}.")
    print("Exact lower integral shell:", dict(sorted(lower_shell.items())))
    print("Exact upper integral shell:", dict(sorted(upper_shell.items())))
    print("Tested mixed representatives:", dict(sorted(candidates.items())))
    print(f"Frame inequality: {left} < {right}. Pure bound {h}; other mixed bound "
          f"{mixed_floor}. Verified minimum {winner}, attained by 1-zeta.")


if __name__ == "__main__":
    main()
