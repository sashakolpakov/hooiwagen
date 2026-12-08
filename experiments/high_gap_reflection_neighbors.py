"""Exact finite checks for HIGH_GAP_REFLECTION_NEIGHBORS.md.

Run with python3 experiments/high_gap_reflection_neighbors.py. The degree-64
case uses the existing C++20 binary-distance certificate. All other checks
use only Python integer arithmetic.
"""

from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def rotate(vector, step):
    """Multiply by X^step in Z[X]/(X^n+1) for 0 <= step < n."""
    if step == 0:
        return vector[:]
    return [-value for value in vector[-step:]] + vector[:-step]


def signed_factor(vector, step, sign):
    return [x + sign * y for x, y in zip(vector, rotate(vector, step))]


def norm2(vector):
    return sum(x * x for x in vector)


def dyadic_valuation(polynomial):
    """For a nonzero word modulo 2, read the order at X=1 exactly."""
    coefficients = sum((a % 2) << i for i, a in enumerate(polynomial))
    assert coefficients
    valuation = 0
    while coefficients.bit_count() % 2 == 0:
        # Polynomial long division by X+1 in F_2[X].
        quotient = 0
        while coefficients.bit_length() >= 2:
            degree = coefficients.bit_length() - 2
            quotient ^= 1 << degree
            coefficients ^= 3 << degree
        assert coefficients == 0
        coefficients = quotient
        valuation += 1
    return valuation


def check_filters(n):
    probe = [(i * i + 3 * i + 2) % 11 - 5 for i in range(n)]
    unit = [1] + [0] * (n - 1)
    count = 0
    for t in range(n):
        bits = [1 << i for i in range(t.bit_length()) if t & (1 << i)]
        total = 0
        for signs in product((-1, 1), repeat=len(bits)):
            b, filtered = unit[:], probe[:]
            for step, sign in zip(bits, signs):
                b = signed_factor(b, step, sign)
                filtered = signed_factor(filtered, step, sign)
            assert dyadic_valuation(b) == t
            total += norm2(filtered)
            count += 1
        multiplicity = 1 << len(bits)
        assert total == multiplicity * multiplicity * norm2(probe)
    return count


def verify_index_two_shell():
    # If [M:M cap L]<=2, every class of M modulo L is killed by 1-X.
    # Both (1-X)y and (1+X)y therefore belong to L. If 0<q(y)<=2, at
    # least one has squared length <=4 by the parallelogram identity.
    # The distance certificate makes all such nonzero vectors frame axes.
    # Recover and check every preimage of each signed axis under both factors.
    n = 64
    source = Path(__file__).with_name("hidden_frame_distance.cpp")
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "frame-distance"
        run(["c++", "-O3", "-std=c++20", str(source), "-o", str(binary)], check=True)
        certificate = run([str(binary)], check=True, capture_output=True, text=True)
    assert "binary distance 20, 260882340 supports" in certificate.stdout
    print(certificate.stdout.strip())
    count = 0
    preimage_energies = set()
    for track, j, axis_sign, factor_sign in product(range(2), range(n), (-1, 1), (-1, 1)):
        # (1+sX)^(-1)2 = sum_{i<n}(-sX)^i.
        poly = rotate([axis_sign * (-factor_sign) ** i for i in range(n)], j)
        target = [0] * n
        target[j] = 2 * axis_sign
        assert signed_factor(poly, 1, factor_sign) == target
        vector = [0] * (2 * n)
        vector[track * n : (track + 1) * n] = poly
        preimage_energies.add(norm2(vector))
        count += 1
    assert count == 512 and preimage_energies == {64}
    print(f"{count} signed-axis preimages, all of squared length 64; no vector through 2")


if __name__ == "__main__":
    print("signed products checked by degree", {n: check_filters(n) for n in (16, 32, 64)})
    verify_index_two_shell()
