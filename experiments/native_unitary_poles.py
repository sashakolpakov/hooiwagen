"""Check the paired local lattices in NATIVE_UNITARY_POLES.md."""

from fractions import Fraction
from itertools import product

P = 3
IDENTITY = ((1, 0), (0, 1))


def multiply(left, right):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, column)) for column in zip(*right))
        for row in left
    )


def determinant(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def inverse(matrix):
    (a, b), (c, d) = matrix
    scale = Fraction(1, determinant(matrix))
    return ((scale * d, -scale * b), (-scale * c, scale * a))


def valuation(value):
    def order(integer):
        exponent = 0
        while integer % P == 0:
            integer //= P
            exponent += 1
        return exponent

    assert value
    return order(value.numerator) - order(value.denominator)


def index_exponent(first, second):
    """Return log_p [first : first intersect second] from their column bases."""
    transition = multiply(inverse(first), second)
    low = min(valuation(x) for row in transition for x in row if x)
    high = valuation(determinant(transition)) - low
    return max(0, low) + max(0, high)


def local_images(linear):
    """List input/output mod-3 residues for every integral image on lifts mod 9."""
    matrix = tuple(tuple(int(P * v) for v in row) for row in linear)
    assert all(matrix[i][j] == P * linear[i][j] for i, j in product(range(2), repeat=2))
    pairs = set()
    for x, y in product(range(P**2), repeat=2):
        u = matrix[0][0] * x + matrix[0][1] * y
        v = matrix[1][0] * x + matrix[1][1] * y
        if u % P == v % P == 0:
            pairs.add(((x % P, y % P), (u // P % P, v // P % P)))
    return pairs


def check_local_charts():
    gauges = [((1, 0), (j, 1)) for j in range(P)] + [((0, -1), (1, 0))]
    native_lines = [((P, -j), (0, 1)) for j in range(P)] + [((1, 0), (0, P))]
    normals = [(1, j) for j in range(P)] + [(0, 1)]
    counts = {-1: 0, 0: 0, 1: 0}
    primitive_two_sided = 0
    for exponents in product((-1, 0, 1), repeat=2):
        smith = ((Fraction(P) ** exponents[0], 0), (0, Fraction(P) ** exponents[1]))
        for left, right in product(gauges, repeat=2):
            g = multiply(multiply(left, smith), right)
            ambient = index_exponent(IDENTITY, g)
            first_pairs = local_images(inverse(g))
            # The conjugate input is admissible precisely when G^t z is integral.
            second_inputs = {z for z, _ in local_images(tuple(zip(*g)))}
            for a, (h, k) in zip(native_lines, normals):
                relative = index_exponent(a, multiply(g, a))
                change = relative - ambient
                counts[change] += 1
                has_primitive = any(
                    (x, y) != (0, 0) and (h * x + k * y) % P == (h * u + k * v) % P == 0
                    for (x, y), (u, v) in first_pairs
                )
                mixed_smith = min(exponents) < 0 < max(exponents)
                if mixed_smith and has_primitive:
                    primitive_two_sided += 1
                if change == -1 or (mixed_smith and has_primitive):
                    assert all((h * y - k * x) % P == 0 for x, y in second_inputs)
    assert all(counts.values()) and primitive_two_sided > 0
    return counts, primitive_two_sided


def check_physical_sign():
    prime, omega = 17, 3
    assert pow(omega, 8, prime) == prime - 1
    other_root = -pow(omega, -1, prime) % prime
    dual_line = {(t, omega * t % prime) for t in range(prime)}
    root_line = {
        (a, b)
        for a, b in product(range(prime), repeat=2)
        if (a + other_root * b) % prime == 0
    }
    assert dual_line == root_line and other_root != omega


def main():
    counts, charts = check_local_charts()
    check_physical_sign()
    # The interval bound thereafter follows by geometric growth of (5/4)^m.
    assert all(5**m > (2 ** (1 + m // 2)) ** 4 for m in (16, 32, 64, 128))
    print(f"Local charts {sum(counts.values())}, index-exponent changes {counts}")
    print(f"Two-sided pole charts with an admissible primitive residue {charts}")
    print("Physical second-root sign at p=17 and native interval endpoints passed")


if __name__ == "__main__":
    main()
