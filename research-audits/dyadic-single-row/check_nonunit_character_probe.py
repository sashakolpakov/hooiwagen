"""Exhaust all multipliers and additive characters of Z4[X]/(X^4+1)."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt

from check_projected_slope_shells import ring_product


N, Q, CAP = 4, 4, 8
RING = list(product(range(Q), repeat=N))
INDEX = {a: i for i, a in enumerate(RING)}
BASIS = [tuple(int(i == j) for i in range(N)) for j in range(N)]


@lru_cache(maxsize=512)
def fourier(values):
    """All positive-sign additive character sums, in exact Gaussian integers."""
    real, imag = list(values), [0] * len(values)
    for stride in (1, 4, 16, 64):
        for block in range(0, len(values), 4*stride):
            for j in range(block, block+stride):
                i0, i1, i2, i3 = (j+d*stride for d in range(4))
                a, b, c, d = (real[i] for i in (i0, i1, i2, i3))
                w, x, y, z = (imag[i] for i in (i0, i1, i2, i3))
                real[i0], imag[i0] = a+b+c+d, w+x+y+z
                real[i1], imag[i1] = a-c-x+z, w-y+b-d
                real[i2], imag[i2] = a-b+c-d, w-x+y-z
                real[i3], imag[i3] = a-c+x-z, w-y-b+d
    return tuple(zip(real, imag))


def gram(rows):
    return tuple(sum(a*b for a, b in zip(x, y))
                 for j, x in enumerate(rows) for y in rows[:j+1])


def main():
    size = len(RING)
    native = [[0] * size for _ in range(CAP+1)]
    for x in product(range(-isqrt(CAP), isqrt(CAP)+1), repeat=N):
        grade = sum(t*t for t in x)
        if grade <= CAP:
            native[grade][INDEX[tuple(t % Q for t in x)]] += 1

    e1 = INDEX[BASIS[0]]
    root_residues = {tuple((sign*t) % Q for t in v)
                     for sign in (1, -1) for v in BASIS}
    expected_e1 = fourier(tuple(native[1]))[e1]
    assert expected_e1 == (2*(N-1), 0)
    # Check sign/index convention at a non-even indicator as well.
    delta = tuple(int(i == e1) for i in range(size))
    assert fourier(delta) == tuple(((1, 0), (0, 1), (-1, 0), (0, -1))[v[0]]
                                    for v in RING)
    ideals = [frozenset(range(size))]
    pi = (1, Q-1, 0, 0)
    while len(ideals[-1]) > 1:
        ideals.append(frozenset(INDEX[ring_product(pi, RING[i], Q)]
                                for i in ideals[-1]))
    images = {group: d for d, group in enumerate(ideals)}
    hist, grades_two = Counter(), Counter()
    rhs_cache = {}
    for s in RING:
        mapping = [INDEX[ring_product(s, x, Q)] for x in RING]
        group = frozenset(mapping)
        d = images[group]
        kernel = mapping.count(INDEX[(0,) * N])
        assert kernel == 2**d and set(Counter(mapping).values()) == {kernel}
        hist[d] += 1
        z = [tuple(row[k] for k in mapping) for row in native]
        if group not in rhs_cache:
            restricted = [tuple(v if i in group else 0 for i, v in enumerate(row))
                          for row in native]
            rhs_cache[group] = gram(restricted), [fourier(row) for row in restricted]
        rhs_gram, rhs_mom = rhs_cache[group]
        assert gram(z) == tuple(kernel*g for g in rhs_gram)

        columns = [RING[mapping[INDEX[b]]] for b in BASIS]
        by_transpose = Counter()
        sums = [fourier(row) for row in z]
        for ei, eta in enumerate(RING):
            xi = tuple(sum(a*b for a, b in zip(eta, col)) % Q for col in columns)
            k = INDEX[xi]
            by_transpose[k] += 1
            for j, moment in enumerate(sums):
                u, v = rhs_mom[j][ei]
                assert moment[k] == (kernel*u, kernel*v)
        assert set(by_transpose.values()) == {kernel}
        for k in set(range(size)).difference(by_transpose):
            assert all(row[k] == (0, 0) for row in sums)

        if d == 0:
            # Grade two for a unit slope only has the (1,1) bidegree.
            actual = sum(a*b for a, b in zip(native[1], z[1]))
            via_probe = (2*N if sums[1][e1] == expected_e1 else 0)
            assert actual == via_probe == (2*N if s in root_residues else 0)
            grades_two[actual] += 1

    assert grades_two == {0: 120, 8: 8}
    print(f"{size} slopes by valuation 0..8: {[hist[d] for d in range(9)]}")
    print(f"{size * size * (CAP+1):,} slope/character/grade moments checked; "
          "equality for every transpose preimage and zero on every missing image")
    print(f"{size * ((CAP+1)*(CAP+2)//2):,} symmetric unprojected Gram entries checked")
    print("Grade-two e1 probe for 128 units: 8 signed monomials gave 8 words, "
          "all other 120 slopes gave zero")


if __name__ == "__main__":
    main()
