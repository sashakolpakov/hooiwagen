"""Exact degree-64 check on the two sides of the Jacobi half, p=2^16+1."""

from fractions import Fraction
from itertools import product as cartesian_product

N = 64
P = 65537
OMEGA = pow(3, (P - 1) // (2 * N), P)


def product(left, right):
    result = [0] * len(left)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            degree = i + j
            result[degree % len(left)] += x * y if degree < len(left) else -x * y
    return result


def jacobi_generator():
    labels = {pow(OMEGA, i, P): i for i in range(2 * N)}
    exponent = (P - 1) // (2 * N)
    character = [None] + [labels[pow(t, exponent, P)] for t in range(1, P)]
    result = [0] * N
    for t in range(2, P):
        power = (character[t] + character[(1 - t) % P]) % (2 * N)
        result[power % N] += 1 if power < N else -1
    return result


def nearest_nonzero_dual_cosets():
    # The nonzero residues of the one-check dual are k*(1,omega,...)/p.
    # Signed rotation preserves their centered squared coefficient norm.
    powers = [pow(OMEGA, j, P) for j in range(N)]
    visited = set()
    best, count = None, 0
    for k in range(1, P):
        if k in visited:
            continue
        residues = [k * w % P for w in powers]
        orbit = set(residues) | {P - t for t in residues}
        assert len(orbit) == 2 * N and orbit.isdisjoint(visited)
        visited.update(orbit)
        energy = sum(min(t, P - t) ** 2 for t in residues)
        if best is None or energy < best:
            best, count = energy, 0
        if energy == best:
            count += len(orbit)
    return Fraction(best, P**2), count


def main():
    assert pow(OMEGA, N, P) == P - 1
    assert P > 2 ** (N // 4)
    # P^(4/n) < (2+sqrt(5))/2, certified by integer comparisons.
    # Equivalently P < (1+sqrt(5)/2)^16; expand the quadratic number.
    rational, radical = 1, 0
    for _ in range(N // 4):
        rational, radical = 2 * rational + 5 * radical, rational + 2 * radical
    delta = 2 ** (N // 4) * P - rational
    assert delta < 0 or delta**2 < 5 * radical**2

    a = jacobi_generator()
    conjugate = [a[0]] + [-c for c in reversed(a[1:])]
    assert product(a, conjugate) == [P] + [0] * (N - 1)
    for j in range(1, 2 * N, 2):
        value = sum(c * pow(OMEGA, i * j, P) for i, c in enumerate(a)) % P
        assert (value == 0) == (j < N)

    dual_min, dual_count = nearest_nonzero_dual_cosets()
    assert dual_min > 1 and dual_count == 128
    # No supported pair of distinct signed coefficient units cancels at omega.
    assert len({sign * pow(OMEGA, i, P) % P
                for sign in (-1, 1) for i in range(N)}) == 2 * N
    base = [0] * N
    base[0], base[6], base[32] = -1, 1, -1
    assert sum(c * pow(OMEGA, i, P) for i, c in enumerate(base)) % P == 0
    lifted = product(a, [c * (-1) ** i for i, c in enumerate(base)])
    assert sum(c * c for c in lifted) == 3 * P
    assert all(sum(c * pow(OMEGA, i * j, P) for i, c in enumerate(lifted)) % P == 0
               for j in range(1, N + 2, 2))

    sharp = [Fraction(1, 2)] * 4
    assert product(sharp, [1, -1, 0, 0]) == [1, 0, 0, 0]
    assert sum(c * c for c in sharp) == 1
    for signs in cartesian_product((-1, 1), repeat=4):
        word = [Fraction(s, 2) for s in signs]
        assert all(c.denominator == 1 for c in product(word, [1, -1, 0, 0]))
        assert sum(c * c for c in word) == 1
    print(f"degree={N} prime={P} root={OMEGA} first_nonintegral_dual_energy={dual_min}")
    print(f"checks=31,32,33 squared_minima={P},{P},{3*P} lower_and_half_shell_sizes={2*N}")


if __name__ == "__main__":
    main()
