"""Recover bounded scalar targets from lists of residues using python-flint.

The replay uses synthetic modular strips with two planted scalar targets.
The extractor receives only the acquired lists, the degree and the radius.
Run python3 experiments/native_stride_lists.py in an environment with python-flint.
"""

from math import gcd, isqrt, lcm

from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly


def price_scalar(lists, radius, degree):
    """Return all bounded integer roots of a certified annihilator, or None."""
    if radius < 1 or degree < 1 or any(d <= 0 for d, _ in lists):
        raise ValueError("radius, degree, and moduli must be positive")
    size = degree + 1
    basis = fmpz_mat([[int(i == j) for j in range(size)] for i in range(size)])
    period = lcm(*(modulus for modulus, _ in lists))
    for modulus, residues in lists:
        for residue in residues:
            values = [
                sum(int(basis[i, j]) * pow(residue, j, modulus) for j in range(size))
                % modulus
                for i in range(size)
            ]
            # The last variable supplies the unknown multiple of the modulus.
            column = fmpz_mat([[value] for value in values + [modulus]])
            reduced, change = column.hnf(transform=True)
            assert change * column == reduced
            assert all(reduced[i, 0] == 0 for i in range(1, size + 1))
            kernel = fmpz_mat(
                [[change[i + 1, j] for j in range(size)] for i in range(size)]
            )
            basis = (kernel * basis).hnf()

    scales = [radius**j for j in range(size)]
    weighted = fmpz_mat(
        [[basis[i, j] * scales[j] for j in range(size)] for i in range(size)]
    ).lll(gram="exact")
    vector = [int(weighted[0, j]) for j in range(size)]
    squared = sum(x * x for x in vector)
    if size * squared >= period**2:
        return None
    assert squared > 0 and all(x % s == 0 for x, s in zip(vector, scales))
    polynomial = fmpz_poly([x // s for x, s in zip(vector, scales)])
    assert all(polynomial(r) % d == 0 for d, residues in lists for r in residues)
    roots = sorted(int(v) for v, _ in polynomial.roots() if abs(v) <= radius)
    return roots, polynomial, int(abs(basis.det())), period**2 // (size * squared)


def synthetic_strips(prime, left, right):
    """Choose 24 strips that contain the two designated target labels."""
    rows = []
    for d in range(1001, 2000, 2):
        if any(d % j == 0 for j in range(3, isqrt(d) + 1, 2)):
            continue
        if (right - left) % d == 0:
            continue
        midpoint, spacing = (
            (left, right - left),
            (right, right - left),
            ((left + right) // 2, (right - left) // 2),
        )[len(rows) % 3]
        numerator = prime * pow(spacing, -1, d) % d
        assert gcd(numerator, d) == 1
        rows.append((d, numerator, midpoint))
        if len(rows) == 24:
            return rows
    raise ValueError("not enough prime strides for the fixture")


def stride_list(prime, radius, strip):
    # The known constraints are y = (m/d)*(z-c) mod p and
    # |d*y-m*(z-c)| <= p. Thus d*y-m*(z-c) is -p, 0 or p.
    d, m, c = strip
    residues = []
    populations = []
    for multiple in (-prime, 0, prime):
        residue = (c - multiple * pow(m, -1, d)) % d
        first = -((radius + residue) // d)
        last = (radius - residue) // d
        if first > last:
            continue
        for index in (first, last):
            z = residue + d * index
            value = m * (z - c) + multiple
            assert abs(z) <= radius and value % d == 0
            # Both endpoints stay within the centered reading interval, so
            # the entire affine progression does too.
            assert 2 * abs(value // d) < prime
        residues.append(residue)
        populations.append(last - first + 1)
    return (d, residues), populations


def accepts(prime, strip, z):
    d, m, c = strip
    y = (m * pow(d, -1, prime) * (z - c) + prime // 2) % prime - prime // 2
    return abs(d * y - m * (z - c)) <= prime


def wrap_indices(prime, strips, z):
    indices = []
    for d, m, c in strips:
        y = (m * pow(d, -1, prime) * (z - c) + prime // 2) % prime - prime // 2
        value = d * y - m * (z - c)
        assert value % prime == 0
        indices.append(value // prime)
    return indices


def joint_fixture_metric(prime, strips, planted):
    a, b = (wrap_indices(prime, strips, z) for z in planted)
    count = len(strips)
    covariance = fmpq_mat([
        [a[i] * a[j] + b[i] * b[j] + fmpq(int(i == j), 100) for j in range(count)]
        for i in range(count)
    ])
    cap = fmpq(11, 10)
    for i in range(count):
        # The one-row projected energy is base + j_i^2 / covariance[i,i].
        assert fmpq(2, 100) + 1 / covariance[i, i] <= cap < 4 / covariance[i, i]
    return covariance.inv(), cap


def main():
    prime = 2**61 - 1
    radius = 10**11
    planted = [-92_345_678_901, 73_456_789_013]
    strips = synthetic_strips(prime, *planted)
    metric, cap = joint_fixture_metric(prime, strips, planted)
    lists = []
    populations = []
    for strip in strips:
        condition, counts = stride_list(prime, radius, strip)
        assert len(set(condition[1])) == 3
        lists.append(condition)
        populations.extend(counts)
    roots, polynomial, index, margin = price_scalar(lists, radius, degree=6)
    period = lcm(*(d for d, _ in lists))
    assert index == period**3
    hits = [z for z in roots if all(accepts(prime, strip, z) for strip in strips)]
    assert hits == planted
    for z in hits:
        j = fmpq_mat([[v] for v in wrap_indices(prime, strips, z)])
        energy = (1 + fmpq(z, radius)**2) / 100 + (j.transpose() * metric * j)[0, 0]
        assert energy <= cap
        print("Joint energy at", z, "=", energy)
    print("Line choices before combining", 3 ** len(lists))
    print("Points per occupied line", min(populations), max(populations))
    print("Common period in bits", period.bit_length())
    print("Squared certificate margin in bits >=", margin.bit_length() - 1)
    print("Polynomial degree", polynomial.degree())
    print("Bounded integer roots", roots)
    print("Verified scalar targets", hits)


if __name__ == "__main__":
    main()
