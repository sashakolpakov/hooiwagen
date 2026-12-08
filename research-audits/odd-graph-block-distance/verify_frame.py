"""Check the complete shell using just G and an ordered integer frame W.

Each block of 512 columns is in signed negacyclic order. Scalar parity checks
are derived from the frame pairings and verified against every Gram column.
"""
import argparse
import gzip
import json
from io import BytesIO
from pathlib import Path

import numpy as np
from flint import nmod_poly

from certify import N, check_minors, factors, multiplication_matrix


def read_data(path):
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    if raw.startswith(b"\x93NUMPY"):
        return np.load(BytesIO(raw), allow_pickle=False)
    rows = raw.splitlines()
    assert rows[0] == b"G=matrix(1024,1024);" and len(rows) == 1025
    matrix = []
    for i, row in enumerate(rows[1:], 1):
        prefix = f"G[{i},]=[".encode()
        assert row.startswith(prefix) and row.endswith(b"];")
        matrix.append(np.fromstring(row[len(prefix):-2], sep=",", dtype=np.int64))
    return np.array(matrix)


def check_polynomial(readings, p):
    ring = nmod_poly([1] + [0]*(N - 1) + [1], p)
    columns = (readings.T % p).tolist()
    common, value = ring, nmod_poly([], p)
    for column in columns:
        left, right = nmod_poly(column[:N], p), nmod_poly(column[N:], p)
        divisor, s, t = common.xgcd(left)
        value = (s*value + t*right) % ring
        common = divisor
        if common == 1:
            break
    assert common == 1, "first track failed to generate the residue ring"
    for column in columns:
        assert value * nmod_poly(column[:N], p) % ring == nmod_poly(column[N:], p)
    return value, ring


def verify(gram, frame):
    d = 2*N
    assert gram.shape == frame.shape == (d, d)
    assert np.issubdtype(gram.dtype, np.signedinteger)
    assert np.issubdtype(frame.dtype, np.signedinteger)
    gram = gram.astype(np.int64, copy=False)
    frame = frame.astype(np.int64, copy=False)
    assert np.array_equal(gram, gram.T)
    assert np.all(gram != -(1 << 63)) and np.all(frame != -(1 << 63))
    cap = int(np.abs(gram).max()) * (d * int(np.abs(frame).max()))**2
    assert cap < 2**63
    readings = frame.T @ gram
    assert np.array_equal(readings @ frame, 6*np.eye(d, dtype=np.int64))
    binary, _ = check_polynomial(readings, 2)
    odd, ring = check_polynomial(readings, 3)
    binary_support = [i for i in range(N) if int(binary[i])]
    shift = binary_support[0] % 32
    assert all(i % 32 == shift for i in binary_support)
    seed = [(i - shift)//32 for i in binary_support]
    rotations = [sum(1 << ((j+i) % 16) for i in seed) for j in range(16)]
    last = image = 0
    minimum = 32
    for i in range(1, 1 << 16):
        word = i ^ (i >> 1)
        image ^= rotations[(word ^ last).bit_length()-1]
        minimum = min(minimum, word.bit_count()+image.bit_count())
        last = word
    assert minimum >= 8
    if shift:
        odd = nmod_poly([0]*(N-shift) + [-1], 3) * odd % ring
    gcd, inverse, _ = odd.xgcd(ring)
    assert gcd == 1
    tested = 0
    positive, negative = factors(1), factors(-1)
    assert positive[1] * negative[1] == ring
    for low, high, field in (positive, negative):
        for multiplier in (odd, inverse):
            rows = check_minors(multiplication_matrix(multiplier, low, high, field))
            tested += sum(row.get("square_minors", 0) for row in rows)
    return dict(dimension=d, columns_checked_mod_both=d, relative_shift=shift,
                binary_seed=seed, binary_distance=minimum, minors=tested,
                squared_minimum=6, signed_shortest_vectors=2*d)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gram", type=Path)
    parser.add_argument("frame", type=Path)
    paths = parser.parse_args()
    print(json.dumps(verify(read_data(paths.gram), read_data(paths.frame)), indent=2))
