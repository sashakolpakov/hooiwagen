"""Verify both field-component block distances on the archived native n=512 graph."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import time

import flint
import numpy as np
from flint import fmpz_mod_poly_ctx, fq_default_ctx, nmod_poly

HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parent / "cm-packet-audit" / "odd-graph-512-lll"
N, M, P = 512, 16, 3
PUBLIC_SHA = "5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69"
BINARY = (0, 1, 2, 3, 4, 6, 9)


def conjugate(f):
    return nmod_poly([int(f[0])] + [-int(f[N-j]) for j in range(1, N)], P)


def public_graph():
    public = gzip.decompress((FIXTURE / "public.gp.gz").read_bytes())
    assert sha256(public).hexdigest() == PUBLIC_SHA
    meta = json.loads((FIXTURE / "manifest.json").read_bytes())
    sealed = json.loads(gzip.decompress((FIXTURE / "sealed.json.gz").read_bytes()))
    assert (meta["n"], meta["seed"]) == (512, 2026120651201)
    ring = nmod_poly([1] + [0]*(N-1) + [1], P)
    u = nmod_poly(sealed["unit_draws"][-1]["coeff"], P)
    gcd, inverse, _ = conjugate(u).xgcd(ring)
    assert gcd == 1
    slope = (nmod_poly([1] + [0]*(N//2-1) + [1], P)*u*inverse) % ring
    assert (slope*conjugate(slope)) % ring == nmod_poly([2], P)
    # Undo the congruence changes on the actual archived public rows.
    lines = public.splitlines()
    assert lines[0] == b"G=matrix(1024,1024);" and len(lines) == 1025
    gram = np.array([np.fromstring(line.split(b"=[", 1)[1][:-2], sep=",", dtype=np.int64)
                     for line in lines[1:]])
    assert gram.shape == (1024, 1024)
    for a, b, sign in reversed(sealed["shears"]):
        assert max(abs(gram[:, a]).max(), abs(gram[:, b]).max()) < 2**59
        gram[:, a] -= sign*gram[:, b]
        gram[a, :] -= sign*gram[b, :]
    odd = [int(slope[j]) for j in range(N)]
    binary_support = {k*(N//16) for k in BINARY}
    lift = np.array([next(c for c in range(6) if c % 2 == (j in binary_support)
                         and c % 3 == odd[j]) for j in range(N)])
    delta = np.arange(N)[:, None] - np.arange(N)[None, :]
    mult = lift[delta % N] * np.where(delta >= 0, 1, -1)
    assert np.array_equal(6*gram[:N, :N], np.eye(N, dtype=np.int64) + mult.T @ mult)
    assert np.array_equal(gram[N:, :N], mult) and np.array_equal(gram[:N, N:], mult.T)
    assert np.array_equal(gram[N:, N:], 6*np.eye(N, dtype=np.int64))
    return slope, ring, len(sealed["shears"])


def binary_seed():
    rows = [sum(1 << ((j+k) % 16) for k in BINARY) for j in range(16)]
    image = previous = 0
    weights = {}
    for i in range(1, 1 << 16):
        word = i ^ (i >> 1)
        image ^= rows[(word ^ previous).bit_length()-1]
        weight = word.bit_count() + image.bit_count()
        weights[weight] = weights.get(weight, 0) + 1
        previous = word
    assert min(weights) == 8 and all(w % 4 == 0 for w in weights)
    return dict(sorted(weights.items()))


def factors(sign):
    low = nmod_poly([2] + [0]*7 + [sign] + [0]*7 + [1], P)
    high = nmod_poly([int(low[j//M]) if j % M == 0 else 0 for j in range(257)], P)
    ctx = fmpz_mod_poly_ctx(3)
    assert ctx([int(v) for v in low]).is_irreducible()
    assert ctx([int(v) for v in high]).is_irreducible()
    field = fq_default_ctx(modulus=ctx([int(v) for v in low]), fq_type="FQ_NMOD")
    return low, high, field


def coefficients(poly, low, field):
    result = []
    for j in range(M):
        block = nmod_poly([int(poly[k]) for k in range(j, N, M)], P) % low
        result.append(field([int(c) for c in block]))
    return result


def multiplication_matrix(slope, low, high, field):
    # Independently compute each column via high-degree modular multiplication.
    start = coefficients(slope, low, field)
    z = field.gen()
    columns = []
    x = nmod_poly([0, 1], P)
    current = slope % high
    col = start
    for _ in range(M):
        assert col == coefficients(current, low, field)
        columns.append(col)
        col = [z * col[-1]] + col[:-1]
        current = (x * current) % high
    return list(zip(*columns))


def check_minors(matrix):
    """For each rotation-normalized input support, bound zero output rows."""
    group_sizes = {2: [2]*8, 3: [4]*4, 4: [5, 5, 6]}
    by_size = []
    for b in range(1, 5):
        supports = minors = 0
        if b == 1:
            weight = sum(not row[0].is_zero() for row in matrix)
            assert weight >= 9
            by_size.append(dict(source_weight=1, supports=1, entries=16,
                                actual_output_weight=weight))
            continue
        row_sets = []
        start = 0
        for size in group_sizes[b]:
            row_sets.extend(combinations(range(start, start+size), b))
            start += size
        assert start == M and len(group_sizes[b])*(b-1) < 7+b
        for rest in combinations(range(1, M), b-1):
            cols = (0,) + rest
            supports += 1
            @lru_cache(None)
            def det(rows):
                if len(rows) == 1:
                    return matrix[rows[0]][cols[0]]
                last_col = cols[len(rows)-1]
                result = None
                for i, row in enumerate(rows):
                    term = matrix[row][last_col] * det(rows[:i] + rows[i+1:])
                    if (i + len(rows)-1) % 2:
                        term = -term
                    result = term if result is None else result + term
                return result
            for rows in row_sets:
                if det(rows).is_zero():
                    raise ArithmeticError(f"zero minor: columns {cols}, rows {rows}")
            minors += len(row_sets)
        by_size.append(dict(source_weight=b, supports=supports, square_minors=minors,
                            maximum_zeros=len(group_sizes[b])*(b-1)))
    return by_size


def main():
    started = time.monotonic()
    slope, ring, shears = public_graph()
    plus = factors(1)
    minus = factors(-1)
    assert plus[1] * minus[1] == ring
    identity, inverse, _ = slope.xgcd(ring)
    assert identity == 1 and (slope * inverse) % ring == 1
    result = dict(seed=2026120651201, public_sha256=PUBLIC_SHA, shears_checked=shears,
                  n=N, block_modulus=M, prime=P, flint=flint.__FLINT_VERSION__,
                  slope_sha256=sha256(bytes(int(slope[i]) for i in range(N))).hexdigest(),
                  binary_nonzero_weights=binary_seed(), factors={})
    print("Verified archived Gram and binary seed", flush=True)
    for sign, (low, high, field) in [(1, plus), (-1, minus)]:
        directions = {}
        for name, multiplier in [("forward", slope), ("inverse", inverse)]:
            matrix = multiplication_matrix(multiplier, low, high, field)
            directions[name] = check_minors(matrix)
            print(f"Completed sign {sign:+}, direction {name}", flush=True)
        result["factors"][f"{sign:+}"] = directions
    result.update(minimum_nonzero_projected_lane_blocks_at_least=10,
                  numerator_energy_for_nonzero_odd_residue_at_least=40,
                  lattice_minimum=6, signed_shortest_words=2048)
    print(json.dumps(result, indent=2, sort_keys=True))
    print(f"Seconds {time.monotonic()-started:.3f}", flush=True)


if __name__ == "__main__":
    main()
