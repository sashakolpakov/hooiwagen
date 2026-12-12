"""Exact grade-three checks for a single split prime. Run with standard Python 3."""

from itertools import combinations, product
from math import comb, isqrt


def is_prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def root_of_order(p, order):
    for a in range(2, p):
        root = pow(a, (p - 1) // order, p)
        if pow(root, order // 2, p) == p - 1:
            return root
    raise ValueError("No primitive root of the requested dyadic order")


def shell_data(n, p, omega):
    # A signed coordinate uses +(i+1) or -(i+1), allowing index zero.
    assert p % (2*n) == 1 and pow(omega, n, p) == p - 1
    coordinates = {}
    for i in range(n):
        value = pow(omega, i, p)
        coordinates[value] = i + 1
        coordinates[-value % p] = -(i + 1)
    assert len(coordinates) == 2*n
    ratios = [u for u in coordinates if (1 + u) % p in coordinates]
    repeated = {1, -2 % p, -pow(2, -1, p) % p}
    valid = set(ratios) - repeated
    assert len(ratios) - len(valid) == 3 * (2 in coordinates)
    return coordinates, valid, len(ratios), 2*n*len(valid)//6


def normalized_shell(coordinates, ratios, p):
    shell = set()
    for u in ratios:
        for a in coordinates:
            values = [a, a*u % p, -a*(1 + u) % p]
            word = tuple(sorted(coordinates[v] for v in values))
            assert len({abs(k) for k in word}) == 3
            shell.add(word)
    return shell


def independent_shell(n, p, omega):
    powers = [pow(omega, i, p) for i in range(n)]
    shell = set()
    for i, j, k in combinations(range(n), 3):
        for a, b, c in product((1, -1), repeat=3):
            if (a*powers[i] + b*powers[j] + c*powers[k]) % p == 0:
                shell.add(tuple(sorted((a*(i+1), b*(j+1), c*(k+1)))))
    return shell


def gcd_degree(order, p):
    # Euclidean algorithm over F_p[X], coefficients in ascending order.
    a = [-1] + [0]*(order-1) + [1]
    b = [0] + [comb(order, j) % p for j in range(1, order+1)]
    while b:
        inverse = pow(b[-1], -1, p)
        while len(a) >= len(b):
            shift = len(a) - len(b)
            scale = a[-1]*inverse % p
            for j, value in enumerate(b):
                a[j+shift] = (a[j+shift] - scale*value) % p
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    return len(a)-1


def wendt(order):
    # Fraction-free determinant of multiplication by (1+X)^order-1
    # modulo X^order-1. The folded constant coefficient is one.
    row = [comb(order, j) for j in range(order)]
    a = [[row[(i-j) % order] for j in range(order)] for i in range(order)]
    sign, previous = 1, 1
    for j in range(order-1):
        pivot = next((k for k in range(j, order) if a[k][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            sign = -sign
        for i in range(j+1, order):
            for k in range(j+1, order):
                numerator = a[j][j]*a[i][k] - a[i][j]*a[j][k]
                a[i][k], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = a[j][j]
    return sign*a[-1][-1]


def jacobi_coefficients(n, p, root):
    """Direct finite character sum for the half-set of positive odd exponents."""
    order = 2*n
    assert pow(root, n, p) == p-1 and (p-1) % order == 0
    logs = {pow(root, k, p): k for k in range(order)}
    char = [None] + [logs[pow(t, (p-1)//order, p)] for t in range(1, p)]
    a = [0]*n
    for t in range(2, p):
        k = (char[t] + char[(1-t) % p]) % order
        a[k % n] += 1 if k < n else -1
    assert sum(x*x for x in a) == p
    return a


def switched_half_witness(n, root, terms):
    """Check an integral shortest vector of a one-switch self-dual lift."""
    p = 12289
    assert p * 100**n < 123**n
    assert sum(sign*pow(root, j, p) for j, sign in terms) % p == 0
    assert len(terms) == len({j for j, _ in terms}) == 3
    order = 2*n
    a = jacobi_coefficients(n, p, root)

    # Conjugate the ternary word, then multiply it by the Jacobi generator.
    word = [0]*n
    for j, sign in terms:
        for i, coeff in enumerate(a):
            k = (i-j) % order
            word[k % n] += sign*coeff*(1 if k < n else -1)
    assert sum(x*x for x in word) == 3*p
    for j in [order-1, *range(3, n, 2)]:
        value = 0
        r = pow(root, j, p)
        for coeff in reversed(word):
            value = (value*r + coeff) % p
        assert value == 0
    print(f"one-switch n={n} modulus={p} checked={n//2} squared_minimum={3*p}")


def main():
    switched_half_witness(512, 10302, [(0, 1), (197, -1), (174, 1)])
    switched_half_witness(1024, 1945, [(0, 1), (879, -1), (19, -1)])
    for n in (4, 8):
        integer = wendt(2*n)
        assert integer != 0
        for p in range(2*n+1, 1000, 2*n):
            if is_prime(p):
                omega = root_of_order(p, 2*n)
                _, _, degree, count = shell_data(n, p, omega)
                assert (integer % p == 0) == (degree > 0)
                assert count == len(independent_shell(n, p, omega))
                if (n, p) == (4, 17):
                    assert degree == 3 and count == 0

    expected = {32: [(257, 128), (449, 64)], 64: [(65537, 128), (65921, 128)]}
    for n in expected:
        start = 2**(n//4)
        found, total = [], 0
        for p in range(start + 1, 2*start, 2*n):
            if not is_prime(p):
                continue
            total += 1
            omega = root_of_order(p, 2*n)
            coordinates, ratios, degree, count = shell_data(n, p, omega)
            assert degree == gcd_degree(2*n, p)
            if count:
                shell = normalized_shell(coordinates, ratios, p)
                assert len(shell) == count and shell == independent_shell(n, p, omega)
                found.append((p, count))
                print(f"n={n} p={p} gcd_degree={degree} shell_size={count} "
                      f"Gaussian_witness={pow(2,n,p)==1}")
        assert found == expected[n]
        assert total == {32: 2, 64: 89}[n]
        print(f"n={n} split_primes={total} with_squared_minimum_three={len(found)}")

    for m, p in [(4, 17), (8, 257), (16, 65537), (32, 641), (32, 6700417)]:
        assert is_prime(p) and pow(2, m, p) == p-1
        n = 2*m
        i = pow(2, m//2, p)
        omega = (1+i) % p
        assert pow(omega, n, p) == p-1
        sign = -1 if m == 4 else 1
        assert (1-omega+sign*pow(omega, m, p)) % p == 0
    print("Five Fermat-divisor instances verified, including both factors of 2^32+1.")


if __name__ == "__main__":
    main()
