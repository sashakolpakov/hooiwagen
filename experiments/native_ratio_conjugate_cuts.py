"""Verify native cuts on an entire family of dyadic ratio residues."""

from anti_quadratic_orbit_readout import rotate
from congruence_dither_anchors import SplitBall, energy, native_rows
from dyadic_binomial_readout import DyadicRing, sigma
from flint import fmpq_mat, fmpz_mod_ctx, fmpz_mod_mat


def b_exponent(n):
    return next(j for j in range(n // 2) if pow(5, j, 2 * n) == 2 * n - 3)


def dyadic_shift(word, j):
    return sigma(word, pow(5, j, 2 * len(word)))


def circular_matrix(values, prime):
    m = len(values)
    ctx = fmpz_mod_ctx(prime)
    return fmpz_mod_mat([[values[(i + j) % m] for j in range(m)] for i in range(m)], ctx)


def pole_panel(n, d, exponents):
    m, b = n // 2, b_exponent(n)
    support = [j for j, coefficient in exponents if coefficient]
    slopes = [2 * d[j] - d[(j + 1) % m] - d[(j + b) % m] for j in range(m)]
    potentials = []
    for j in range(m):
        d_total = sum(d[(j + i + 1) % m] + d[(j + i + b) % m] for i in support)
        potentials.append([d_total + slopes[(j + i) % m] for i in support])
    common_order = sum(min(row) for row in potentials)
    witnesses = [j for j, row in enumerate(potentials) if row.count(min(row)) == 1]
    return slopes, common_order, witnesses


def check_native_poles(n, prime, omega):
    residue = (pow(omega, n, prime**2) + 1) % (prime**2)
    assert residue % prime == 0
    root = (omega - prime * (residue // prime) * pow(n * omega ** (n - 1), -1, prime)) % prime**2
    assert pow(root, n, prime**2) + 1 == prime**2
    normalized = []
    for j in range(n // 2):
        site = pow(root, pow(5, j, 2 * n), prime**2)
        a = (2 - site) ** 2 % prime**2
        b = (2 - pow(site, 5, prime**2)) * (2 - pow(site, -3, prime**2)) % prime**2
        if b % prime:
            normalized.append(0)
        else:
            assert b and a % prime
            normalized.append(a * pow(b // prime, -1, prime) % prime)
    rank = circular_matrix(normalized, prime).rank()
    assert rank >= n // 2 - 2
    print(f"scaled native ratio support={[i for i, x in enumerate(normalized) if x]} rank={rank}")


def local_ratio_source(n, bits):
    ring = DyadicRing(n, bits)
    m, b = n // 2, b_exponent(n)
    nonconstant = [j for j in range(n) if j not in (0, m)]
    columns = []
    for j in nonconstant:
        unit = tuple(int(i == j) for i in range(n))
        first, second = dyadic_shift(unit, 1), dyadic_shift(unit, b)
        columns.append([2 * unit[i] - first[i] - second[i] for i in nonconstant])
    target = fmpq_mat([[int(j == 1) << (bits - 2)] for j in nonconstant])
    coeff = fmpq_mat(columns).transpose().inv() * target
    x = [0] * n
    for j, value in zip(nonconstant, coeff.tolist()):
        item = value[0]
        assert item.q % 2 and item.p % (1 << ((bits + 1) // 2)) == 0
        x[j] = int(item.p) * pow(int(item.q), -1, ring.modulus) % ring.modulus
    f = ring.add(ring.one, x)
    h = ring.multiply(
        ring.multiply(f, f),
        ring.power(ring.multiply(dyadic_shift(f, 1), dyadic_shift(f, b)), -1),
    )
    assert h == ring.add(ring.one, [0, 1 << (bits - 2)] + [0] * (n - 2))
    return h


def main():
    n, prime, omega, bits = 16, 65537, 2, 16
    m = n // 2
    weights = [pow(omega, j, prime) for j in range(n)]
    cap = min(map(energy, native_rows(prime, weights)))
    assert pow(omega, n, prime) == prime - 1 and prime <= cap**m < prime**2
    assert min(energy(f) for f in SplitBall(prime, weights, cap).fiber(0, cap) if any(f)) == cap == 5
    check_native_poles(n, prime, omega)

    # (1-Z)(1+Z^4) vanishes on a coarse affine family, not merely on constants.
    exponents = ((0, 1), (1, -1), (4, 1), (5, -1))
    slopes, common_order, witnesses = pole_panel(n, [1] + [0] * (m - 1), exponents)
    assert sorted(slopes) == [-1, -1, 0, 0, 0, 0, 0, 2]
    assert witnesses and common_order == 0 and (1 << bits) > len(exponents) * (2 * cap)**len(exponents)
    h = local_ratio_source(n, bits)
    ring = DyadicRing(n, bits)
    row = tuple(sum(c * dyadic_shift(h, j)[i] for j, c in exponents) % ring.modulus for i in range(n))
    assert not any(row) and all(dyadic_shift(h, j) != h for j in range(1, m))
    norm = ring.one
    for j in range(m):
        norm = ring.multiply(norm, dyadic_shift(h, j))
    assert norm == ring.one
    for _ in range(2 * n):
        assert h != ring.one
        h = tuple(x % ring.modulus for x in rotate(h))
    print(f"broad ratio relation excluded through B={cap}, bits={bits}, unique-pole positions={witnesses}")
    print("control is a local ratio with norm one, no nontrivial fixed shift and no torsion coincidence")


if __name__ == "__main__":
    main()
