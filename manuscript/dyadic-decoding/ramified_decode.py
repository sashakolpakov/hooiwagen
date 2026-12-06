#!/usr/bin/env python3
"""Exact coefficient-metric decoding of a fractional dyadic cyclotomic ideal.

Requires Python 3 and SymPy, with basis_decode.py in the same directory.
Run `python3 ramified_decode.py` for exact comparisons against that decoder.

For instance, `decode_ideal([[1, -1], [-1, -1]], (1, 0))` decodes a
target in the Gaussian ideal (1-i). Omit the target for a shortest vector.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import lcm, prod

from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form

from basis_decode import cut_states, cycle_labels, decode, nearest


def _valuation_two(value):
    """Return v_2 of a positive integer."""
    return (value & -value).bit_length() - 1


def _bit_reversed_order(n):
    bits = (n - 1).bit_length()
    return tuple(int(f"{i:0{bits}b}"[::-1], 2) for i in range(n))


def _odd_part(basis):
    n = basis.rows
    denominator = lcm(*(int(x.q) for x in basis))
    integral = hermite_normal_form((denominator * basis).applyfunc(int))
    if integral.cols != n:
        raise ValueError("the column basis must have full rank")
    shifted = (-integral[-1:, :]).col_join(integral[:-1, :])
    if hermite_normal_form(integral.row_join(shifted)) != integral:
        raise ValueError("the lattice is not closed under the signed negacyclic shift")

    index = prod(int(integral[i, i]) for i in range(n))
    # v_pi(I) = v_2(index) - n*v_2(denominator), since Norm(pi)=2.
    twos = _valuation_two(index)
    common_twos, residue = divmod(twos, n)
    scale = Fraction(1 << common_twos, denominator)
    normalized = integral / (1 << common_twos)
    assert all(x.is_Integer for x in normalized)
    normalized = normalized.applyfunc(int)
    if not residue:
        return normalized, scale, residue

    # For Lambda=I/scale of index 2^residue * odd_index, add odd_index*R.
    # This leaves Lambda unchanged locally at every odd prime and gives
    # the entire ring locally at two. The original Lambda is therefore
    # the intersection of this odd ideal and (1-zeta)^residue R.
    odd_index = index >> twos
    odd = hermite_normal_form(normalized.row_join(odd_index * eye(n)))
    return odd, scale, residue


@dataclass
class _Interval:
    # (left state, right state, surviving bit, nonzero flag) -> (cost, choice).
    # A leaf choice is an integer coefficient. An inner choice is two child keys.
    entries: dict
    left: "_Interval | None" = None
    right: "_Interval | None" = None


def _leaf(left, right, generator, modulus, goal, denominator, svp):
    period, before, after = cycle_labels(generator, modulus, left, right)
    assert period % 2
    left_ids = {state: i for i, state in enumerate(left)}
    right_ids = {state: i for i, state in enumerate(right)}
    entries = {}
    for label, sources in before.items():
        for old, a in sources:
            for new, b in after.get(label, ()):
                endpoints = (left_ids[old], right_ids[new])
                for bit in (0, 1):
                    offset = b - a
                    if offset % 2 != bit:
                        offset += period
                    value = nearest(offset, 2 * period, goal, denominator)
                    flag = svp and value != 0
                    entries[(*endpoints, bit, flag)] = (
                        (denominator * value - goal) ** 2, value)
                    if svp and value == 0:
                        alternative = 2 * period
                        entries[(*endpoints, bit, True)] = (
                            (denominator * alternative) ** 2, alternative)
    return _Interval(entries)


def _join(left, right, equal_bits):
    by_start = {}
    for key, (cost, _) in right.entries.items():
        by_start.setdefault(key[0], []).append((key, cost))
    entries = {}
    for left_key, (left_cost, _) in left.entries.items():
        start, middle, bit, flag = left_key
        for right_key, right_cost in by_start.get(middle, ()):
            _, end, other_bit, other_flag = right_key
            if equal_bits and bit != other_bit:
                continue
            surviving = bit if equal_bits else bit ^ other_bit
            key = (start, end, surviving, flag or other_flag)
            cost = left_cost + right_cost
            if key not in entries or cost < entries[key][0]:
                entries[key] = (cost, (left_key, right_key))
    return _Interval(entries, left, right)


def _coefficients(interval, key):
    _, choice = interval.entries[key]
    if interval.left is None:
        yield choice
    else:
        yield from _coefficients(interval.left, choice[0])
        yield from _coefficients(interval.right, choice[1])


def _ramified_word(odd, target, order, residue):
    n = odd.rows
    svp = target is None
    denominator = 1 if svp else lcm(*(x.denominator for x in target))
    goals = [0] * n if svp else [int(denominator * target[i]) for i in order]
    ordered = odd.extract(order, range(n))
    inverse = ordered.inv()
    modulus = lcm(*(int(x.q) for x in inverse))
    quotient = modulus * inverse
    cuts = cut_states(ordered, inverse, quotient, modulus)
    left = next(cuts)
    widths = [len(left)]
    level = []
    for i, right in enumerate(cuts):
        generator = tuple(int(x) % modulus for x in quotient[:, i])
        level.append(_leaf(left, right, generator, modulus, goals[i], denominator, svp))
        widths.append(len(right))
        left = right

    # Bit reversal makes lower and upper halves adjacent at every reduction.
    # At length 2h the code requires either an admissible xor in C(h,s)
    # or two identical halves with their common word in C(h,s-h).
    while len(level) > 1:
        half = len(level) // 2
        equal_bits = residue > half
        level = [_join(level[i], level[i + 1], equal_bits)
                 for i in range(0, 2 * half, 2)]
        if equal_bits:
            residue -= half
    root = level[0]
    allowed = [(0, 0, bit, svp) for bit in ((0,) if residue else (0, 1))]
    best = min((key for key in allowed if key in root.entries),
               key=lambda key: root.entries[key][0])
    word = [0] * n
    for i, value in zip(order, _coefficients(root, best)):
        word[i] = value
    return word, Fraction(root.entries[best][0], denominator**2), tuple(widths)


def decode_ideal(basis, target=None):
    """Return (witness, squared distance, odd cut widths) using exact rationals.

    The columns of the nonsingular square basis generate an ideal in the
    power basis 1,zeta,...,zeta^(n-1) of Q[zeta], zeta^n=-1, n a power
    of two. A rational vector requests closest-vector decoding, including
    a zero target. None requests a nonzero shortest vector. The witness
    uses the original coordinate order. The n+1 widths are for the odd
    part of the ideal in bit-reversed coordinate order, including both
    endpoints. For maximum width W the decoder uses O(n W^3) operations
    up to polynomial bit factors. It requires no prime factorization.
    """
    basis = Matrix(basis)
    n = basis.rows
    if not n or n & (n-1) or basis.cols != n or any(not x.is_Rational for x in basis):
        raise ValueError("a square rational column basis of power-of-two dimension is required")
    if target is not None:
        target = Matrix(target)
        if len(target) != n or min(target.shape) != 1 or any(not x.is_Rational for x in target):
            raise ValueError("the target must be an exact rational vector of the lattice dimension")
        target = tuple(Fraction(x) for x in target)

    odd, scale, residue = _odd_part(basis)
    scaled_target = None if target is None else tuple(x / scale for x in target)
    order = _bit_reversed_order(n)
    if residue:
        word, cost, widths = _ramified_word(odd, scaled_target, order, residue)
    else:
        word, cost, widths = decode(odd, scaled_target, order)
    witness = tuple(scale * x for x in word)
    squared = scale**2 * cost
    assert all(x.is_Integer for x in basis.inv() * Matrix(witness))
    assert target is not None or any(witness)
    assert squared == sum((x - y)**2 for x, y in zip(witness, target or (0,)*n))
    return witness, squared, widths


def examples():
    def compare(basis, target):
        n = basis.rows
        order = _bit_reversed_order(n)
        for goal in (None, target, (0,) * n):
            word, squared, widths = decode_ideal(basis, goal)
            # Independent DP on the entire ideal, including its power of two.
            _, reference, _ = decode(basis, goal, order)
            assert squared == reference
            assert all(x.is_Integer for x in basis.inv() * Matrix(word))
            assert len(widths) == n + 1 and widths[0] == widths[-1] == 1
        return widths

    for n in (2, 4, 8):
        zeta = (-eye(n)[-1:, :]).col_join(eye(n)[:-1, :])
        pi = eye(n) - zeta
        target = tuple(Fraction((-1)**i * (i+2), 3+i) for i in range(n))
        # The second factor only changes the input column basis.
        change = eye(n)
        change[0, -1] = -2
        powers = tuple(sorted({-n-1, -1, 0, 1, n//2, n-1, n, n+1}))
        for a in powers:
            assert compare(pi**a * change, target) == (1,)*(n+1)
        print(f"n={n}: SVP, signed target and zero target agree for v_pi={powers}")

    # P/bar(P) for P=(2+i), using (2+i)/(2-i)=(2+i)^2/5.
    gaussian = Matrix([[2, -1], [1, 2]])**2 / 5
    pi = Matrix([[1, 1], [-1, 1]])
    for a in (-3, 0, 3):
        widths = compare(gaussian * pi**a, (Fraction(-7, 4), Fraction(13, 6)))
    print(f"n=2: mixed valuations over 5, v_pi=(-3,0,3), odd widths={widths}")

    # One of the two primes over 3 in degree 8 is (3,zeta^4+zeta^2-1).
    n = 8
    zeta = (-eye(n)[-1:, :]).col_join(eye(n)[:-1, :])
    prime = hermite_normal_form((3*eye(n)).row_join(zeta**4 + zeta**2 - eye(n)))
    widths = compare((eye(n)-zeta)**3 * prime / 5,
                     tuple(Fraction(2*i-9, i+5) for i in range(n)))
    print(f"n=8: prime over 3, denominator 5, v_pi=3, odd widths={widths}")


if __name__ == "__main__":
    examples()
