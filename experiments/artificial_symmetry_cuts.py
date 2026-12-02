"""Exact two-projector descent on the native degree-64 prime ideal.

Run: python3 experiments/artificial_symmetry_cuts.py
Requires python-flint. The lifts use only the input prime and root:
one child-ideal LLL basis, then Babai in its rotations by 1 and eta.
This is a finite replay, not a uniform descent or runtime theorem.
"""

from fractions import Fraction
import json
from time import perf_counter

from flint import fmpz_mat

import native_cofactor as native


def energy(vector):
    return sum(value * value for value in vector)


def rotate(vector, exponent):
    """Multiplication by a power of the appropriate negacyclic root."""
    size = len(vector)
    result = [0] * size
    for index, value in enumerate(vector):
        quotient, position = divmod(index + exponent, size)
        result[position] = value * (-1 if quotient % 2 else 1)
    return tuple(result)


def gram_schmidt(rows):
    orthogonal, norms = [], []
    for row in rows:
        vector = list(map(Fraction, row))
        for previous, norm in zip(orthogonal, norms):
            coefficient = sum(a * b for a, b in zip(row, previous)) / norm
            vector = [a - coefficient * b
                      for a, b in zip(vector, previous)]
        norm = sum(value * value for value in vector)
        assert norm > 0
        orthogonal.append(vector)
        norms.append(norm)
    return orthogonal, norms


def babai_residual(target, rows, orthogonal, norms):
    """Exact rational nearest-plane rounding, with ties rounded upward."""
    residual = list(target)
    for row, previous, norm in reversed(list(zip(rows, orthogonal, norms))):
        coefficient = sum(a * b for a, b in zip(residual, previous)) / norm
        nearest = (2 * coefficient.numerator + coefficient.denominator) // (
            2 * coefficient.denominator)
        residual = [a - nearest * b for a, b in zip(residual, row)]
    return tuple(residual)


def projector_pieces(vector, lift):
    """E_u(a+zeta*b)=a-u*b and G_u(a+zeta*b)=(u+zeta)*b."""
    even, odd = vector[::2], vector[1::2]
    product = native.multiply(lift, odd)
    residual = tuple(a - b for a, b in zip(even, product))
    first = tuple(residual[index // 2] if index % 2 == 0 else 0
                  for index in range(len(vector)))
    second = tuple(product[index // 2] if index % 2 == 0 else odd[index // 2]
                   for index in range(len(vector)))
    assert tuple(a + b for a, b in zip(first, second)) == vector
    return first, second


def phase_scan(vector, lift, prime, root):
    """All child-root relative phases in the even and odd charts."""
    minimum = energy(vector)
    count = 0
    for chart in (0, 1):
        first, second = projector_pieces(rotate(vector, chart), lift)
        assert native.evaluate(first, root, prime) == 0
        assert native.evaluate(second, root, prime) == 0
        candidates = [first, second]
        candidates.extend(tuple(a + b for a, b in zip(
            first, rotate(second, 2 * phase)))
            for phase in range(len(vector)))
        for candidate in candidates:
            count += 1
            value = energy(candidate)
            if value:
                assert native.evaluate(candidate, root, prime) == 0
                minimum = min(minimum, value)
    return minimum, count


def sparse(vector):
    return [[index, value] for index, value in enumerate(vector) if value]


def main():
    started = perf_counter()
    degree, prime, root = native.DEGREE, native.PRIME, native.ROOT
    size, child_root = degree // 2, root * root % prime
    assert native.is_prime(prime)
    assert pow(root, degree, prime) == prime - 1

    # Row basis of Q=(p, eta-beta), computed solely from p and beta.
    rows = [[0] * size for _ in range(size)]
    rows[0][0] = prime
    for index in range(1, size):
        rows[index][0] = -pow(child_root, index, prime)
        rows[index][index] = 1
    original = fmpz_mat(rows)
    reduced, transform = original.lll(transform=True, delta=0.99, eta=0.51)
    assert transform * original == reduced
    assert abs(int(transform.det())) == 1
    assert abs(int(reduced.det())) == prime
    rows = [[int(value) for value in row] for row in reduced.tolist()]
    assert all(native.evaluate(row, child_root, prime) == 0 for row in rows)
    orthogonal, norms = gram_schmidt(rows)

    target = (-root,) + (0,) * (size - 1)
    lifts = [rotate(babai_residual(rotate(target, -rotation), rows,
                                   orthogonal, norms), rotation)
             for rotation in (0, 1)]
    assert all(native.evaluate(lift, child_root, prime) == -root % prime
               for lift in lifts)
    assert [energy(lift) for lift in lifts] == [4, 3]

    anchor = (-root, 1) + (0,) * (degree - 2)
    assert native.evaluate(anchor, root, prime) == 0
    trace = []
    phase_result = None
    for rotation, lift in enumerate(lifts):
        first, second = projector_pieces(anchor, lift)
        assert native.evaluate(first, root, prime) == 0
        assert native.evaluate(second, root, prime) == 0
        assert 0 < energy(second) < energy(anchor)
        trace.append({"rotation": rotation, "from": energy(anchor),
                      "to": energy(second), "other_piece_energy": energy(first),
                      "witness": sparse(second)})
        anchor = second
        if rotation == 0:
            phase_minimum, phase_count = phase_scan(anchor, lift, prime, root)
            assert phase_minimum == 5
            phase_result = {"minimum": phase_minimum,
                            "candidates_checked": phase_count,
                            "child_roots": degree, "charts": 2}

    assert [step["to"] for step in trace] == [5, 4]
    assert all(not native.constant_positive_shell(weight) for weight in (1, 2, 3))
    # Below energy four, every nonzero integer vector has signed-unit
    # coefficients. These complete rotation-normalized shells suffice.
    assert energy(anchor) == 4
    print(json.dumps({
        "status": "PASS", "degree": degree, "prime": prime, "root": root,
        "child_root": child_root,
        "child_basis_determinant": prime,
        "lll_transform_unimodular": True,
        "largest_gram_schmidt_fraction_bits": max(
            max(value.numerator.bit_length(), value.denominator.bit_length())
            for row in orthogonal for value in row),
        "lifts": [{"rotation": rotation, "energy": energy(lift),
                   "coefficients": sparse(lift)}
                  for rotation, lift in enumerate(lifts)],
        "descent": trace, "first_projector_phase_scan": phase_result,
        "minimum_squared_norm": 4,
        "lower_shells_checked_completely": [1, 2, 3],
        "elapsed_seconds": round(perf_counter() - started, 4),
        "scope": "one input-only two-projector replay; no uniform hitting bound",
    }, indent=2))


if __name__ == "__main__":
    main()
