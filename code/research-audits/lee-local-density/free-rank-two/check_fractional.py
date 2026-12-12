"""Exact Euclidean minimum in I^-1 minus R for three split-prime fixtures.

Only integer arrays are used. For each p-primary dual class, the binary choices
are minimized independently in the residue classes of positions modulo Q.
"""

from fractions import Fraction

import numpy as np


def residue_generator(n, p, root, block, checks):
    odd = [1]
    for j in range(checks):
        alpha = pow(root, 2 * j + 1, p)
        new = [0] * (len(odd) + 1)
        for index, value in enumerate(odd):
            new[index] -= alpha * value
            new[index + 1] += value
        odd = [value % p for value in new]
    odd.extend([0] * (n - len(odd)))
    return np.array(
        [u + p * ((int(i in (0, block)) - u) % 2) for i, u in enumerate(odd)],
        dtype=np.int64,
    )


def exact_fractional_minimum(block, checks, expected):
    n, p, root = 128, 257, 3
    assert pow(root, n, p) == p - 1 and checks in (1, 2)
    den = 2 * p
    first = np.array([pow(root, j, p) for j in range(n)], dtype=np.int64)
    second = np.array([pow(root, 3*j, p) for j in range(n)], dtype=np.int64)
    second_labels = np.arange(p if checks == 2 else 1, dtype=np.int64)[:, None]
    min_odd = None
    argmin = None
    winner = None
    for a in range(p):
        raw = (2 * (a * first + second_labels * second)) % den
        dist = np.minimum(raw, den - raw)
        by_block = dist.reshape(len(raw), n // block, block)
        base_costs = (by_block**2).sum(axis=1)
        toggled_costs = ((p - by_block)**2).sum(axis=1)
        costs = np.minimum(base_costs, toggled_costs).sum(axis=1)
        if a == 0:
            costs[0] = np.iinfo(np.int64).max  # Price pure dyadic classes separately.
        idx = int(costs.argmin())
        if min_odd is None or costs[idx] < min_odd:
            min_odd = int(costs[idx])
            argmin = (a, idx) if checks == 2 else (a,)
            toggles = (toggled_costs[idx] < base_costs[idx]).astype(np.int64)
            residues = (raw[idx] + p * np.tile(toggles, n // block)) % den
            winner = np.where(residues > p, residues - den, residues)

    dyadic = Fraction(n, 4*block)
    odd = Fraction(min_odd, den**2)
    answer = min(dyadic, odd)
    assert answer == expected
    assert (winner @ winner) == min_odd

    # The enumerated class lives in the Euclidean dual. Conjugation gives a
    # word of I^-1. Verify its products against both ideal generators directly.
    y = np.concatenate((winner[:1], -winner[:0:-1]))
    g = residue_generator(n, p, root, block, checks)
    product = np.convolve(g, y)
    folded = product[:n].copy()
    folded[:-1] -= product[n:]
    assert np.all(folded % den == 0)
    assert np.any(y % den != 0) and (y @ y) == min_odd
    if dyadic < odd:
        dy = np.zeros(n, dtype=np.int64)
        dy[::block] = p
        y = np.concatenate((dy[:1], -dy[:0:-1]))
        prod = np.convolve(g, y)
        assert np.all((prod[:n] - np.pad(prod[n:], (0,1))) % den == 0)
        assert Fraction(int(y @ y), den**2) == answer
    count = (1 << block) * p**checks
    print(f"n={n} p={p} Q={block} checks={checks} total classes={count}")
    print(f"  dyadic={dyadic}, nontrivial odd part={odd} at {argmin}, "
          f"minimum outside R={answer}")


if __name__ == "__main__":
    exact_fractional_minimum(2, 1, Fraction(2556, 257))
    exact_fractional_minimum(4, 2, Fraction(2017, 257))
    exact_fractional_minimum(32, 2, Fraction(1))
