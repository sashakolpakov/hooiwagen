"""Exact projected-block SVP/CVP replay. Python 3 and SymPy.

The small-dimensional leaf solver enumerates a proved bounding box using an
input witness. Its cost depends on the basis and radius. The theorem uses
a single-exponential CVP algorithm at each leaf for its asymptotic bound.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt

from sympy import Matrix, Rational, diag, eye

from block_profile import (block_profile, integral_multiple, multiplication_matrix,
                           prime_basis, rational_hnf, shift_matrix)
from ramified_decode import _bit_reversed_order, _coefficients, _Interval, _join


def floor_sqrt(value):
    value = F(value)
    return isqrt(value.numerator // value.denominator)


def integer_interval(center, radius_sq):
    center = F(center)
    den = center.denominator
    rad = floor_sqrt(radius_sq * den**2)
    return range(-((rad-center.numerator)//den), (center.numerator+rad)//den+1)


def reduced_basis(basis):
    integral, den = integral_multiple(basis)
    return integral.T.lll().T / den


def cut_states(lattice, quotient, modulus, cut):
    # A completable prefix is the prefix of a lattice word. Thus its
    # syndrome lies in the span of the prefixes of the lattice basis.
    gen = quotient[:, :cut] * lattice[:cut, :]
    generators = {
        tuple(int(x) % modulus for x in gen[:, j]) for j in range(gen.cols)}
    zero = (0,)*lattice.rows
    states, seen = [zero], {zero}
    for s in states:
        for g in generators:
            t = tuple((a+b) % modulus for a, b in zip(s, g))
            if t not in seen:
                states.append(t)
                seen.add(t)
    return states


def block_decode(basis, degree, target=None):
    """Return one witness, its original squared distance and the measured profile."""
    basis = Matrix(basis)
    prof = block_profile(basis, degree)
    n, a = basis.rows, prof.projected_basis
    e = n//degree
    order = [[i+k*e for k in range(degree)] for i in _bit_reversed_order(e)]
    ordered = [j for block in order for j in block]
    lattice = diag(*([a.inv()]*e)) * prof.stripped_basis[ordered, :]
    assert all(x.is_Integer for x in lattice)
    quotient, modulus = integral_multiple(lattice.inv())
    cuts = [cut_states(lattice, quotient, modulus, i*degree) for i in range(e+1)]
    assert tuple(map(len, cuts)) == prof.widths

    # A/rho A has two elements. A nonzero row gives its quotient bit.
    rho = a.inv() * (eye(degree)-shift_matrix(degree)) * a
    assert rho.det() == 2 and all(x.is_Integer for x in rho)
    parity = next(row for row in (2*rho.inv()).tolist() if any(int(x)%2 for x in row))
    svp = target is None
    target = Matrix([0]*n if svp else target)
    if min(target.shape) != 1 or len(target) != n or any(not x.is_Rational for x in target):
        raise ValueError("expected an exact rational target of the lattice dimension")
    target = target.reshape(n, 1)
    short = reduced_basis(basis)
    if svp:
        candidate = min((short[:, j] for j in range(n)), key=lambda c: c.dot(c))
    else:
        candidate = short * (short.inv()*target).applyfunc(round)
    gap = candidate-target
    cap = F(gap.dot(gap))
    invgram = (a.T*a).inv()
    level = []
    for i, indices in enumerate(order):
        t = target[indices, :]
        center = a.inv()*t
        ranges = [integer_interval(F(center[k]), cap*F(invgram[k,k])) for k in range(degree)]
        syndromes = quotient[:, i*degree:(i+1)*degree]
        right_ids = {s: j for j, s in enumerate(cuts[i+1])}
        entries = {}
        for digits in product(*ranges):
            v = a*Matrix(digits)
            offset = v-t
            cost = F(offset.dot(offset))
            if cost > cap:
                continue
            bit = int(sum(c*z for c, z in zip(parity, digits))) % 2
            shift = tuple(int(x) % modulus for x in syndromes*Matrix(digits))
            for j, old in enumerate(cuts[i]):
                new = tuple((x+y) % modulus for x, y in zip(old, shift))
                if new in right_ids:
                    key = (j, right_ids[new], bit, svp and any(digits))
                    if key not in entries or cost < entries[key][0]:
                        entries[key] = (cost, tuple(v))
        level.append(_Interval(entries))
    residue = prof.residue
    while len(level) > 1:
        half = len(level)//2
        equal = residue > half
        level = [_join(left, right, equal) for left, right in zip(level[::2], level[1::2])]
        if equal:
            residue -= half
    root = level[0]
    best = min((k for k in root.entries if k[3] == svp and (not residue or not k[2])),
               key=lambda k: root.entries[k][0])
    witness = [0]*n
    for indices, values in zip(order, _coefficients(root, best)):
        for j, value in zip(indices, values):
            witness[j] = value
    cost = root.entries[best][0]
    assert all(x.is_Integer for x in basis.inv()*Matrix(witness))
    assert sum((x-y)**2 for x,y in zip(witness, target)) == cost
    assert not svp or any(witness)
    return witness, cost, prof


def direct_ball(basis, target, radius):
    """Enumerate the original lattice ellipsoid by exact rational LDL, with ties."""
    b = reduced_basis(basis)
    n = b.rows
    svp = target is None
    center = [F(x) for x in b.inv()*Matrix([0]*n if svp else target)]
    lower, diagonal = (b.T*b).LDLdecomposition()
    tri = [[F(c) for c in row] for row in lower.T.tolist()]
    scales = [F(diagonal[k,k]) for k in range(n)]
    digits, best, ties = [0]*n, radius, 0

    def search(k, spent):
        nonlocal best, ties
        if k < 0:
            if not svp or any(digits):
                if spent < best:
                    best, ties = spent, 0
                ties += int(spent == best)
            return
        middle = center[k] - sum(tri[k][j]*(digits[j]-center[j]) for j in range(k+1,n))
        for z in integer_interval(middle, (best-spent)/scales[k]):
            cost = spent + scales[k]*(z-middle)**2
            if cost <= best:
                digits[k] = z
                search(k-1, cost)
    search(n-1, F(0))
    assert ties
    return best, ties


def examples():
    n, d, p, omega = 8, 2, 17, 3
    shift = shift_matrix(n)
    pi, extended = eye(n)-shift, 2*eye(n)+shift**4
    prime = prime_basis(n, p, omega, 1)
    fourier = multiplication_matrix([pow(omega,-j,p) for j in range(n)])
    inverse = rational_hnf(eye(n).row_join(fourier/p))
    assert abs(prime.det()) == p and abs(inverse.det()) == Rational(1,p)
    target = [Rational(x,11) for x in (9,-13,18,4,-17,11,7,-3)]
    for label, raw, expected_r, det_a, expected in (
        ('integral', pi * extended * prime, 1, 5, ((20,80), (F(838,121),1), (0,1))),
        ('fractional', pi**-5 * extended.inv() * inverse, 3, F(1,340),
         ((F(1,17),16), (F(302,10285),1), (0,1)))):
        # Change the input columns without changing the physical ideal.
        scramble = eye(n)
        scramble[1,0], scramble[n-1,2] = 7, -3
        basis = rational_hnf(raw) * scramble
        data = []
        for goal, check in zip((None, target, [0]*n), expected):
            _, cost, prof = block_decode(basis, d, goal)
            reference, ties = direct_ball(basis, goal, cost)
            assert cost == reference and (cost,ties) == check
            assert abs(prof.projected_basis.det()) == det_a
            assert prof.residue == expected_r and prof.widths == (1,17,17,17,1)
            data.append(f'{cost} ({ties})')
        print(f'{label}: r={prof.residue}, det(A)={abs(prof.projected_basis.det())}, '
              f'widths={prof.widths}; SVP, CVP, zero CVP [cost (ties)]: '+', '.join(data))


if __name__ == '__main__':
    examples()
