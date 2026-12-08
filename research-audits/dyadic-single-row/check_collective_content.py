"""Exact split-prime mask and denominator checks for the degree-16384 example."""

from itertools import product


def main():
    degree = 16384
    period = degree // 2
    modulus = 2 * degree
    prime = 65537
    width = 128
    assert all(prime % k for k in range(2, 257))
    omega = 9
    assert pow(omega, degree, prime) == prime - 1
    group = list(product(range(2), range(period)))
    exponents = {(-1) ** sign * pow(5, j, modulus) % modulus for sign, j in group}
    roots = {pow(omega, a, prime) for a in exponents}
    assert len(roots) == degree and all(pow(x, degree, prime) == prime - 1 for x in roots)

    def add(x, y):
        return (x[0] ^ y[0], (x[1] + y[1]) % period)

    support = {(0, j) for j in range(width)}
    support.update(product(range(2), range(0, period, width)))
    assert len(support) == 255
    assert prime ** len(support) < 2 ** (degree // 4)
    differences = {(a ^ b, (i - j) % period) for a, i in support for b, j in support}
    assert len(differences) == degree

    def shift(a):
        return {add(x, a) for x in support}

    second = (1, 1)
    common = support & shift(second)
    assert common
    third = next(g for g in group if common.isdisjoint(shift(g)))
    assert not (support & shift(second) & shift(third))
    print(f"Degree {degree}, {len(roots)} distinct residue roots, {len(support)} chosen primes")
    print(f"All {len(differences)} relative shifts have a common prime")
    print(f"Shifts (0, 0), {second}, {third} have unit collective gcd")
    print(f"65537^255 < 2^4096; denominator gap certifies {2 * degree} root minima")


if __name__ == "__main__":
    main()
