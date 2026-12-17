"""Evaluate phase grades by sliding the omitted coordinate block."""
from flint import fmpz_poly
import numpy as np


def block_phase(row, stride, twice=False):
    degree = len(row)
    size = degree + stride
    blocks = size // stride
    order = 2*size if twice else size
    extended = [int(x)*(-1 if twice and j % 2 else 1) for j, x in enumerate(row)] + [0]*stride
    product = fmpz_poly(extended) * fmpz_poly(extended[::-1])
    square = int(product[size - 1])
    cyclic = [square] + [int(product[size - 1 + k] + product[k - 1]) for k in range(1, size)]
    limit = int(np.iinfo(np.int64).max)
    use_array = 32*size*blocks*max(map(abs, extended))**2 < limit
    starts = [(degree - i) % size for i in range(size)]
    if use_array:
        first = np.asarray(extended, dtype=np.int64)
        repeated = np.asarray(extended + extended, dtype=np.int64)

    def grades(values, base):
        if use_array:
            group_sums = np.tile(values.reshape(blocks, stride).sum(axis=0), blocks)
            prices = values*(blocks*values - 2*group_sums)
            scans = np.concatenate(([0], np.cumsum(np.concatenate((prices, prices)))))
            return base + (scans[stride:stride + size] - scans[:size])[starts]
        sums = [sum(values[j::stride]) for j in range(stride)]
        prices = [x*(blocks*x - 2*sums[i % stride]) for i, x in enumerate(values)]
        rolling = sum(prices[:stride])
        windows = [rolling]
        for j in range(1, size):
            rolling += prices[(j + stride - 1) % size] - prices[j - 1]
            windows.append(rolling)
        return [base + windows[start] for start in starts]

    singles = grades(first if use_array else extended, square)
    i = int(np.argmin(singles)) if use_array else min(range(size), key=singles.__getitem__)
    best = (int(singles[i]), 0, i, 0)
    for mode, sign in ((1, -1), (2, 1)):
        for k in range(order):
            relative = k % size
            s = -sign if twice and k % 2 else sign
            raw_square = 2*(square + s*cyclic[relative])
            if use_array:
                following = size - relative
                values = first + s*repeated[following:following + size]
                possible = grades(values, raw_square)
                possible[possible <= 0] = limit
                i = int(possible.argmin())
                q = int(possible[i])
                if q == limit:
                    continue
            else:
                values = [x + s*extended[(j - relative) % size] for j, x in enumerate(extended)]
                positive = ((score, j) for j, score in enumerate(grades(values, raw_square)) if score > 0)
                q, i = min(positive, default=(None, 0))
                if q is None:
                    continue
            best = min(best, (q, mode, i, (i + k) % order))

    def correction(phase):
        shift = phase % size
        rotated = extended[-shift:] + extended[:-shift] if shift else extended
        omitted = rotated[degree:]
        return [(x - omitted[j % stride])*(-1 if twice and (j + phase) % 2 else 1)
                for j, x in enumerate(rotated[:degree])]

    _, mode, i, j = best
    word = correction(i)
    if mode == 0:
        return word, ['rotate', i]
    sign = -1 if mode == 1 else 1
    return [a + sign*b for a, b in zip(word, correction(j))], ['two rotations', i, sign, j]
