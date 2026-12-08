#!/usr/bin/env python3
"""Check the squared minimum from the frozen 2026-12-06 fixture and its archived shears.

This is a native-chart certificate of a fixed public Gram. The archived shears
are supplied; this does not find a chart for a new Gram. Requires numpy and
python-flint. All polynomials, ranks and Gram entries are exact.
"""
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from flint import fmpz_mod_poly_ctx, fq_default_ctx, nmod_poly

FIXTURE = Path(__file__).resolve().parents[1] / 'cm-packet-audit' / 'odd-graph-512-lll'
PUBLIC_SHA = '5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69'
N, SITES = 512, 16
GROUPS = (range(0, 5), range(5, 10), range(10, 16))


def gram_chart():
    payload = gzip.decompress((FIXTURE / 'public.gp.gz').read_bytes())
    assert hashlib.sha256(payload).hexdigest() == PUBLIC_SHA
    lines = payload.splitlines()
    assert lines[0] == b'G=matrix(1024,1024);' and len(lines) == 1025
    rows = []
    for i, line in enumerate(lines[1:], 1):
        prefix = f'G[{i},]=['.encode()
        assert line.startswith(prefix) and line.endswith(b'];')
        rows.append(np.fromstring(line[len(prefix):-2], dtype=np.int64, sep=','))
    gram = np.stack(rows)
    assert gram.shape == (2*N, 2*N)
    shears = json.loads(gzip.decompress((FIXTURE / 'sealed.json.gz').read_bytes()))['shears']
    for a, b, sign in reversed(shears):
        assert a != b and sign in (-1, 1)
        # Each operation affects one column and then one row. These bounds
        # prove fixed-width integer arithmetic remains exact throughout.
        assert max(abs(gram[:, a]).max(), abs(gram[:, b]).max()) < 2**59
        gram[:, a] -= sign * gram[:, b]
        gram[a, :] -= sign * gram[b, :]
    f = gram[N:, :N]
    assert np.array_equal(gram, gram.T)
    assert np.array_equal(gram[N:, N:], 6 * np.eye(N, dtype=np.int64))
    coeff = f[:, 0]
    rows, cols = np.indices((N, N))
    assert np.array_equal(f, np.where(rows >= cols, 1, -1) * coeff[(rows-cols) % N])
    assert max(abs(coeff)) <= 5
    assert np.array_equal(6 * gram[:N, :N], np.eye(N, dtype=np.int64) + f.T @ f)
    binary = {i for i, t in enumerate(coeff) if t % 2}
    seed = {0, 1, 2, 3, 4, 6, 9}
    assert binary == {32*i for i in seed}
    return nmod_poly([int(x) % 3 for x in coeff], 3), seed


def binary_distance(seed):
    shift = sum(1 << i for i in seed)
    slopes = [((shift << j) | (shift >> (16-j))) & 65535 for j in range(16)]
    values = [0] * 65536
    minimum = 32
    for x in range(1, 65536):
        bit = x & -x
        values[x] = values[x ^ bit] ^ slopes[bit.bit_length()-1]
        minimum = min(minimum, x.bit_count() + values[x].bit_count())
    assert minimum == 8
    return minimum


def matrix(slope, field):
    eta = field.gen()
    blocks = [field([int(slope[j + SITES*k]) for k in range(N//SITES)]) for j in range(SITES)]
    return [[blocks[(row-col) % SITES] * (eta if row < col else 1)
             for col in range(SITES)] for row in range(SITES)]


def rotations(size):
    def canonical(s):
        return min(tuple(sorted((j+i) % SITES for j in s)) for i in range(SITES))
    return sorted({canonical(v) for v in combinations(range(SITES), size)})


def nonsingular(a):
    if len(a) == 1:
        return a[0][0] != 0
    if len(a) == 2:
        return a[0][0] * a[1][1] != a[0][1] * a[1][0]
    for j in range(len(a)-2):
        pivot = next((k for k in range(j, len(a)) if a[k][j] != 0), None)
        if pivot is None:
            return False
        a[j], a[pivot] = a[pivot], a[j]
        inv = a[j][j].inverse()
        for k in range(j+1, len(a)):
            ratio = a[k][j] * inv
            for l in range(j+1, len(a)):
                a[k][l] -= ratio * a[j][l]
    return a[-2][-2] * a[-1][-1] != a[-2][-1] * a[-1][-2]


def main():
    slope, seed = gram_chart()
    binary = binary_distance(seed)
    ring = nmod_poly([1] + [0]*(N-1) + [1], 3)
    g, inverse, _ = slope.xgcd(ring)
    assert g == 1
    inverse %= ring
    assert slope*inverse % ring == 1
    small_ring = nmod_poly([1]+[0]*31+[1],3)
    _, factors = small_ring.factor()
    assert len(factors) == 2 and all(f.degree() == 16 and k == 1 for f,k in factors)
    counts = [0]*4
    supports = [rotations(b) for b in range(1, 5)]
    print('Public SHA-256', PUBLIC_SHA)
    print('Binary seed distance', binary, 'cyclic support orbits', list(map(len,supports)))
    for f, _ in factors:
        modulus = fmpz_mod_poly_ctx(3)([int(x) for x in f])
        field = fq_default_ctx(modulus=modulus)
        # fq_default objects can be truthy even when they represent zero.
        # Controls exercise singularity, row exchange and a singular suffix.
        zero, one = field.zero(), field.one()
        assert not nonsingular([[zero]])
        assert nonsingular([[zero, one, zero], [one, zero, zero], [zero, zero, one]])
        assert not nonsingular([[zero, one, zero], [one, zero, zero], [zero, one, zero]])
        subtotal = 0
        for direction in [slope, inverse]:
            mat = matrix(direction, field)
            for b, choices in enumerate(supports, 1):
                # A nonzero input on b columns has at most b-1 output
                # zeros in each group. Its total support on both lanes
                # is at least b + 16 - 3*(b-1) > 9 for b <= 4.
                assert b + SITES - len(GROUPS)*(b-1) > 9
                for cols in choices:
                    for group in GROUPS:
                        for rows in combinations(group, b):
                            minor = [[mat[i][j] for j in cols] for i in rows]
                            assert nonsingular(minor), (f, b, cols, rows)
                            subtotal += 1
                            counts[b-1] += 1
        print(f, 'both directions, nonsingular minors', subtotal)
    print('Minors by input support size:', counts, 'total:', sum(counts))
    print('Every nonzero odd graph word has >9 occupied track-blocks.')
    print('Physical squared minimum 6; 2048 signed axes.')


if __name__ == '__main__':
    main()
