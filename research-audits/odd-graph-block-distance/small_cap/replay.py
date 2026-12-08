"""Certify minimum six on the frozen degree-512 graph. Requires numpy and python-flint."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json

import numpy as np
from flint import fmpz_mod_poly_ctx, fq_default_ctx, nmod_poly


N = 512
BLOCKS = 8
LOWER = N // BLOCKS
SOURCE = Path(__file__).resolve().parents[2] / "cm-packet-audit/odd-graph-512-lll"
SEALED_HASH = "b59513e4fa13fbc5953168211fdf33ebd23c70ac272fbb4e9263e5ba6d5b031f"
GRAM_HASH = "5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69"
SEED_SITES = (0, 1, 2, 3, 4, 6, 9)


def frozen(name, digest):
    raw = gzip.decompress((SOURCE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return raw


def binary_seed():
    seed = sum(1 << i for i in SEED_SITES)
    rotations = [((seed << j) | (seed >> (16 - j))) & 65535 for j in range(16)]
    table = [0] * (1 << 16)
    weights = Counter({0: 1})
    for x in range(1, 1 << 16):
        bit = x & -x
        y = table[x ^ bit] ^ rotations[bit.bit_length() - 1]
        table[x] = y
        weights[x.bit_count() + y.bit_count()] += 1
    assert len(set(table)) == len(table)
    assert min(w for w in weights if w) == 8 and all(w % 4 == 0 for w in weights)
    return dict(sorted(weights.items()))


def involution(a):
    return nmod_poly([int(a[0])] + [-int(a[N - j]) for j in range(1, N)], 3)


def grade_check_matrix(field, multipliers, top_modulus):
    eta = field.gen()
    assert eta**LOWER == -field.one()

    def split(poly):
        return [
            field([int(poly[i]) for i in range(j, N, BLOCKS)]) for j in range(BLOCKS)
        ]

    matrix = [[] for _ in range(BLOCKS)]
    for poly in multipliers:
        pieces = split(poly)
        for col in range(BLOCKS):
            values = [
                pieces[(row - col) % BLOCKS] * (eta if row < col else field.one())
                for row in range(BLOCKS)
            ]
            shifted = (poly * nmod_poly([0] * col + [1], 3)) % top_modulus
            assert values == split(shifted)
            for row, entry in enumerate(values):
                matrix[row].append(entry)
    return matrix


def fixed_row_minors(field, matrix, rows):
    # Laplace expansion of each minor on the same prefix of 'rows'.
    previous = {0: field.one()}
    columns = range(len(matrix[0]))
    for size, row in enumerate(rows, start=1):
        current = {}
        for subset in combinations(columns, size):
            mask = sum(1 << c for c in subset)
            value = field.zero()
            for pos, col in enumerate(subset):
                term = matrix[row][col] * previous[mask ^ (1 << col)]
                value = value - term if (size - 1 + pos) % 2 else value + term
            current[mask] = value
        previous = current
    return previous


def check_component(modulus, multipliers, top_modulus):
    coeffs = [int(v) for v in modulus.coeffs()]
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(3)(coeffs), fq_type="FQ_NMOD")
    matrix = grade_check_matrix(field, multipliers, top_modulus)
    all_rows = combinations(range(BLOCKS), 6)
    first = fixed_row_minors(field, matrix, next(all_rows))
    remaining = {mask for mask, determinant in first.items() if determinant.is_zero()}
    zero_first = len(remaining)
    row_sets = 1
    for rows in all_rows:
        if not remaining:
            break
        other = fixed_row_minors(field, matrix, rows)
        remaining = {mask for mask in remaining if other[mask].is_zero()}
        row_sets += 1
    assert len(first) == 8008 and not remaining
    return {"factor": str(modulus), "six_subsets": len(first), "zero_first_minors": zero_first,
            "row_sets_needed": row_sets, "deficient_subsets": len(remaining)}


def bind_public_gram(slope, shears):
    # The columns synthesize (x, f*x+6z) in the original two power bases.
    binary = {32 * j for j in SEED_SITES}
    f = [next(v for v in range(6) if v % 3 == int(slope[j]) and v % 2 == (j in binary))
         for j in range(N)]
    idx = np.arange(N)
    offset = idx[:, None] - idx[None, :]
    multiplication = np.array(f, dtype=np.int64)[offset % N] * np.where(offset < 0, -1, 1)
    identity = np.eye(N, dtype=np.int64)
    xx = multiplication.T @ multiplication + identity
    assert not np.any(xx % 6)
    gram = np.block([[xx // 6, multiplication.T], [multiplication, 6 * identity]])
    # Native basis coordinate z_0=1 yields the physical pair (0,6).
    witness = [0] * (2 * N)
    witness[N] = 1
    for dst, src, sign in shears:
        assert max(abs(gram[:, dst]).max(), abs(gram[:, src]).max()) < 2**59
        gram[:, dst] += sign * gram[:, src]
        gram[dst, :] += sign * gram[src, :]
        witness[src] -= sign * witness[dst]
    raw = frozen("public.gp.gz", GRAM_HASH)
    lines = raw.splitlines()
    assert lines[0] == b"G=matrix(1024,1024);" and len(lines) == 2 * N + 1
    for i, line in enumerate(lines[1:]):
        prefix = f"G[{i+1},]=[".encode()
        assert line.startswith(prefix) and line.endswith(b"];")
        original = np.fromstring(line[len(prefix):-2].decode("ascii"), sep=",", dtype=np.int64)
        assert np.array_equal(gram[i], original)
    support = [(i, v) for i, v in enumerate(witness) if v]
    energy = sum(x * int(gram[i, j]) * y for i, x in support for j, y in support)
    assert energy == 6 and np.max(np.abs(gram)) == 26600
    return {"gram_sha256": GRAM_HASH, "matched_integer_entries": int(gram.size),
            "shears": len(shears), "public_witness_nonzero_zero_based": support,
            "public_witness_energy": energy}


def main():
    data = json.loads(frozen("sealed.json.gz", SEALED_HASH))
    draws = data["unit_draws"]
    assert len(draws) == 1 and draws[0]["attempt"] == 0 and len(draws[0]["coeff"]) == N
    u = nmod_poly(draws[0]["coeff"], 3)
    top = nmod_poly([1] + [0] * (N - 1) + [1], 3)
    x = nmod_poly([0, 1], 3)
    numerator = ((1 + x**(N // 2)) * u) % top
    denominator = involution(u)
    gcd, reciprocal, _ = denominator.xgcd(top)
    assert gcd == 1
    slope = (numerator * reciprocal) % top
    assert (slope * denominator) % top == numerator
    assert (slope * involution(slope)) % top == nmod_poly([2], 3)
    lower = nmod_poly([1] + [0] * (LOWER - 1) + [1], 3)
    leading, factors = lower.factor()
    assert leading == 1 and len(factors) == 2
    assert sorted((f.degree(), e) for f, e in factors) == [(32, 1), (32, 1)]
    assert factors[0][0] * factors[1][0] == lower
    results = [check_component(f, (-numerator, denominator), top)
               for f, _ in sorted(factors, key=lambda v: int(v[0][16]))]
    print(json.dumps({"degree": N, "block_classes": BLOCKS, "binary_weights": binary_seed(),
                      "components": results, "public": bind_public_gram(slope, data["shears"]),
                      "physical_cap": 4, "nonzero_words_through_cap": 0,
                      "minimum_squared": 6}, indent=2))


if __name__ == "__main__":
    main()
