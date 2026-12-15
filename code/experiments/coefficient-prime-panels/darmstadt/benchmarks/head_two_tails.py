"""Exclude an unrestricted 128-coordinate head with one or two arbitrary tail coefficients."""
import argparse
import gzip
import hashlib
import json
import math
import re
import time
from collections import Counter
from pathlib import Path

from flint import fmpz_mat

from block_sections import checked_input
from mixed_address import gs_floor

HERE = Path(__file__).resolve().parent
GRID = 1 << 112
HEAD = 128
CHANNELS = ((0, 1, 4, 11, 23, 50),
            (0, 2, 5, 13, 21, 35, 59, 89),
            (0, 1, 8, 17, 31, 42, 60, 85, 99, 113))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def object_digest(value):
    return digest(json.dumps(value, separators=(",", ":")).encode())


def representatives(rank, stride):
    tail = [i for i in range(rank) if i % stride]
    singles = sorted({(u % stride,) for u in tail})
    pairs = set()

    def anchor(u, v):
        return (u % stride, (v - u + u % stride) % rank)

    for i, u in enumerate(tail):
        for v in tail[i + 1:]:
            pairs.add(min(anchor(u, v), anchor(v, u)))
    return singles, sorted(pairs), len(tail)


def verify(rank, cache, checkpoint):
    p, powers, cap, _, input_hash = checked_input(rank, cache)
    stride = rank // HEAD
    amplitude = math.isqrt(cap)
    bp = powers[::stride]
    assert len(bp) == HEAD and pow(bp[1], HEAD, p) == p - 1
    assert p**2 > cap**HEAD  # Excludes a nonzero head with empty tail by its field norm.

    archive = checkpoint.read_bytes()
    matrix_bytes = gzip.decompress(archive)
    matrix = fmpz_mat([list(map(int, row.split()))
                       for row in re.findall(rb'\[([^\[\]]+)\]', matrix_bytes)])
    assert matrix.nrows() == matrix.ncols() == HEAD and abs(matrix.det()) == p
    assert all(entry % p == 0 for entry in matrix * fmpz_mat(HEAD, 1, bp))
    rhs = fmpz_mat(HEAD, 1, [p] + [0] * (HEAD - 1))
    dual = matrix.solve(rhs)
    assert all(entry.denominator == 1 for entry in dual)
    w = [int(entry) for entry in dual]
    assert matrix * fmpz_mat(HEAD, 1, w) == rhs
    k = w[0] % p
    assert k
    for offset in set().union(*CHANNELS):
        for h in range(HEAD):
            index = h + offset
            entry = w[index] if index < HEAD else -w[index - HEAD]
            assert (entry - k * bp[offset] * bp[h]) % p == 0

    # Grid distance has two contributions: head length times the dual norm,
    # and at most half a grid unit for each unit of tail amplitude.
    norm_sq = sum(t*t for t in w)
    head_error = math.isqrt(GRID**2 * cap * norm_sq) // p + 1
    assert (head_error * p)**2 >= GRID**2 * cap * norm_sq
    error = head_error + amplitude
    assert 2 * error < GRID
    scale = max(1, error // amplitude)
    labels = []
    for power in powers:
        residue = k * power % p
        label = (2 * GRID * residue + p) // (2 * p)
        assert abs(2 * (p * label - GRID * residue)) <= p
        labels.append(label % GRID)
    labels += [-x % GRID for x in labels]

    singles, pairs, tail_count = representatives(rank, stride)
    rows = []
    for sites in singles + pairs:
        d = len(sites)
        for channels in CHANNELS:
            h = len(channels)
            basis = [[scale * (i == j) for j in range(d)]
                     + [labels[u + stride*c] for c in channels] for i, u in enumerate(sites)]
            basis.extend([[0]*d + [GRID * (i == j) for j in range(h)] for i in range(h)])
            lower = gs_floor(basis)
            allowance = cap * scale**2 + h * error**2
            if lower > allowance:
                break
        rows.append([sites, h, lower, allowance])
    excluded = sum(lower > allowance for _, _, lower, allowance in rows)
    return dict(rank=rank, board_cap=cap, source_hnf_sha256=input_hash,
                child_archive_sha256=digest(archive), child_matrix_sha256=digest(matrix_bytes),
                dual_column_sha256=object_digest(w), ordered_orbit_inventory_sha256=object_digest(singles+pairs),
                raw_tail_sites=tail_count, raw_unordered_tail_pairs=tail_count*(tail_count-1)//2,
                single_orbits=len(singles), pair_orbits=len(pairs), checked=len(rows), excluded=excluded,
                channels_used=dict(sorted((str(k), v) for k,v in Counter(row[1] for row in rows).items())),
                exact_row_sha256=object_digest(rows), complete=excluded == len(rows),
                worst_ratio_millionths=min(10**6 * lo // cost for _, _, lo, cost in rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rank", type=int, choices=(512, 1024))
    parser.add_argument("--cache", type=Path, help="official HNF cache; missing inputs are downloaded")
    parser.add_argument("--checkpoint", type=Path, help="defaults to the packaged child basis")
    parser.add_argument("--literal", action="store_true", help="also require identical recorded FLINT floors")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires Python assertions")
    start, cpu = time.monotonic(), time.process_time()
    checkpoint = args.checkpoint or HERE / f"tower-{args.rank}-child128.fplll.gz"
    result = verify(args.rank, args.cache, checkpoint)
    assert result["complete"]
    expected = json.loads((HERE / "head-two-tails.json").read_text())["cases"][str(args.rank)]["certificate"]
    # Different exact LLL choices may give other valid floors. The inventory and
    # the original input must match; --literal checks the measured run as well.
    for key in ("board_cap", "source_hnf_sha256", "ordered_orbit_inventory_sha256", "checked", "excluded"):
        assert result[key] == expected[key], key
    if args.literal:
        assert result == expected
    print(json.dumps(dict(certificate=result, literal_match=result == expected,
                          wall_seconds=time.monotonic()-start, cpu_seconds=time.process_time()-cpu)))


if __name__ == "__main__":
    main()
