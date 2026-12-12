"""Exact split-prime ranks for the relative trace image after physical cuts."""

from itertools import combinations, product
from math import gcd


def functional_kernel(rows, reading):
    """By integer row operations, split off the gcd of one integral reading."""
    pivot = None
    kernel = []
    for row in rows:
        b = reading(row)
        if b == 0:
            kernel.append(row)
            continue
        if pivot is None:
            pivot = row
            continue
        a = reading(pivot)
        while b:
            quotient, remainder = divmod(a, b)
            pivot, row = row, [x - quotient * y for x, y in zip(pivot, row)]
            a, b = b, remainder
        kernel.append(row)
    return kernel, abs(reading(pivot)) if pivot is not None else 0


def integral_index(rows, n):
    index = 1
    for j in range(n):
        rows, width = functional_kernel(rows, lambda v, j=j: v[j])
        assert width > 0
        index *= width
    return index


def shift(word, amount):
    n = len(word)
    return [word[(j - amount) % n] * (-1 if (j - amount) // n % 2 else 1)
            for j in range(n)]


def modular_rank(rows, p):
    pivots = {}
    for row in rows:
        row = [x % p for x in row]
        for j, pivot in sorted(pivots.items()):
            if row[j]:
                a = row[j]
                row = [(x - a * y) % p for x, y in zip(row, pivot)]
        j = next((j for j, x in enumerate(row) if x), None)
        if j is not None:
            scale = pow(row[j], -1, p)
            pivots[j] = [x * scale % p for x in row]
    return len(pivots)


def free_span(n, p, omega, sites):
    """Return predicted codimension and the measured one from the rotated kernel."""
    blocks = [[j // 2 for j in sites if j % 2 == b] for b in (0, 1)]
    assert all(blocks)
    d = n // 2
    for indices in blocks:
        for i in indices:
            d = gcd(d, i - indices[0])
    pivot, *others = sites
    rows = []
    for i in others:
        v = [0] * n
        v[i] = 1
        v[pivot] = -pow(omega, i - pivot, p)
        rows.append(v)
    # The remaining integral basis row p*e_pivot is zero here.  The full
    # span contains pR because there is a free site in both parities.
    rank = modular_rank((shift(v, j) for j in range(0, n, 2) for v in rows), p)
    assert n - rank == d
    return d


def main():
    n, p, omega = 8, 17, 3
    small_count = 0
    for mask in range(1 << n):
        sites = [i for i in range(n) if mask >> i & 1]
        if {i % 2 for i in sites} == {0, 1}:
            free_span(n, p, omega, sites)
            small_count += 1
    print(f"n={n}: {small_count} two-parity supports checked")

    n, p, omega = 64, 67073, 1266
    roots = [pow(omega, j, p) for j in range(n)]
    f = [int(i == 44) - int(i in (0, 18, 41)) for i in range(n)]
    assert sum(x * y for x, y in zip(f, roots)) % p == 0
    assert sum(x * x for x in f) == 4
    # All nonzero words of energy <=3 have distinct signed unit positions.
    assert all(sum(a * b for a, b in zip(t, signs)) % p
               for k in (1, 2, 3) for t in combinations(roots, k)
               for signs in product((-1, 1), repeat=k))
    for k in (2, 6):
        moves = [[a - b for a, b in zip(shift(f, 2 * j), f)] for j in range(1, k + 1)]
        assert modular_rank(moves, p) == k
        free = [i for i in range(n) if all(row[i] == 0 for row in moves)]
        d = free_span(n, p, omega, free)
        assert d == 1
        print(f"n={n}: {k} independent exact minimum-to-minimum moves, "
              f"{len(free)} free sites, normalized index 1")
    sites = [i for i in range(n) if i % 16 in (0, 3)]
    d = free_span(n, p, omega, sites)
    assert d == 8
    print(f"n={n}: {len(sites)} sites in two prescribed lanes, normalized index p^{d-1}")

    # N has zero sum separately on even and odd positions.  Its S-span is
    # (1-Y)R, of index 4.  Compute the actual integral index after imposing
    # the native prime independently by integer row operations.
    n, p, omega = 16, 65537, 2
    assert pow(omega, n, p) == p - 1
    assert p ** (n - 6) > 512 ** n
    rows = [[0] * n for _ in range(n)]
    rows[0][0] = p
    for j in range(1, n):
        rows[j][j] = 1
        rows[j][0] = -pow(omega, j, p)
    rows, _ = functional_kernel(rows, sum)
    rows, _ = functional_kernel(rows, lambda v: sum(v[::2]) - sum(v[1::2]))
    relative = integral_index([shift(v, j) for j in range(0, n, 2) for v in rows], n)
    assert relative == 4 * p
    print(f"n={n}: two full-support normals, integral span index {relative}, "
          "normalized index 4")


if __name__ == "__main__":
    main()
