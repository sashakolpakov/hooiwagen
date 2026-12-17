"""Extend a reduced Hooiwagen frame in the same literal organizer HNF."""
import argparse
import json
from pathlib import Path
import time

from flint import fmpz_mat
import numpy as np

from refine import read
from run import Basis, cpu, digest


def extend(original, rows, dimension):
    """Keep the old frame and append nearest-plane-corrected HNF rows."""
    previous = len(rows)
    if not 1 <= previous < dimension <= original.rank:
        raise ValueError("The new support must extend the saved prefix")
    if any(len(row) != previous for row in rows):
        raise ValueError("The saved prefix must be square")
    old = fmpz_mat(rows)
    if abs(old.det()) != original.column[0]:
        raise ValueError("The saved basis does not span the original prefix")
    for row in rows:
        original.verify(row + [0] * (original.rank - previous))

    # Round the exact old-basis coordinates of each large HNF lift
    # along e_0. This leaves small integral targets for nearest plane.
    first = old.inv().tolist()[0]
    numerators = [int(x.numerator) for x in first]
    denominators = [int(x.denominator) for x in first]
    lifts = list(map(int, original.column[previous:dimension]))
    rounded = [[(2*v*a+b)//(2*b) for a, b in zip(numerators, denominators)] for v in lifts]
    products = (fmpz_mat(rounded) * old).tolist()
    heads = [[-int(x) for x in row] for row in products]
    for value, head in zip(lifts, heads):
        head[0] += value
    if max(abs(x) for head in heads for x in head) >= 2**40:
        raise ValueError("An integral remainder exceeds the QR range")
    largest_before = 1 + max(sum(x*x for x in head) for head in heads)

    # QR proposes integer coefficients. Apply them exactly in the old
    # basis to preserve the congruence, and retain the smaller head.
    packed = np.array(heads, dtype=np.int64)
    q, triangular = np.linalg.qr(np.array(rows, dtype=np.float64).T, mode="reduced")
    projected = packed @ q
    correction = np.zeros_like(packed)
    for j in reversed(range(previous)):
        column = np.rint(projected[:, j] / triangular[j, j])
        if not np.all(np.isfinite(column)) or np.abs(column).max() >= 2**35:
            raise ValueError("The proposed correction exceeds the QR range")
        correction[:, j] = column.astype(np.int64)
        projected[:, :j+1] -= column[:, None] * triangular[None, :j+1, j]
    products = (fmpz_mat(correction.tolist()) * old).tolist()
    for i, (old_head, blend) in enumerate(zip(heads, products)):
        new_head = [int(x-y) for x, y in zip(old_head, blend)]
        if sum(x*x for x in new_head) < sum(x*x for x in old_head):
            heads[i] = new_head

    added = dimension - previous
    frame = [row + [0] * added for row in rows]
    frame.extend(head + [int(i == j) for j in range(added)] for i, head in enumerate(heads))
    if max(abs(x) for row in frame for x in row) >= 2**55:
        raise ValueError("The exact frame exceeds the downstream worker range")
    for row in frame:
        original.verify(row + [0] * (original.rank - dimension))
    if abs(fmpz_mat(frame).det()) != original.column[0]:
        raise ValueError("The resulting frame does not span the extended prefix")
    return frame, largest_before, 1 + max(sum(x*x for x in head) for head in heads)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("basis", type=Path)
    parser.add_argument("parent", type=Path)
    parser.add_argument("dimension", type=int)
    parser.add_argument("output", type=Path, help="Basename of the .basis and .json outputs")
    args = parser.parse_args()
    start, wall = cpu(), time.monotonic()
    original = Basis.read(read(args.fixture))
    raw = read(args.basis)
    parent_raw = args.parent.read_bytes()
    parent = json.loads(parent_raw)
    if original.sha != parent["hnf_sha"] or digest(raw) != parent["basis_sha"]:
        raise ValueError("The original HNF or frame differs from the parent receipt")
    saved = [list(map(int, line.split())) for line in raw.splitlines()]
    if len(saved) != parent["basis_rank"]:
        raise ValueError("Saved frame has the wrong prefix length")
    rows, before, after = extend(original, saved, args.dimension)
    payload = "".join(" ".join(map(str, row)) + "\n" for row in rows).encode()
    args.output.with_suffix(".basis").write_bytes(payload)
    report = dict(rank=original.rank,index=original.index,seed=original.seed,hnf_sha=original.sha,
                  basis_sha=digest(payload),input_basis_sha=digest(raw),parent_sha=digest(parent_raw),
                  basis_rank=args.dimension,basis_absdet=original.column[0],parent_dimension=len(saved),
                  appended_q_before_nearest_plane=before,appended_q_after_nearest_plane=after,
                  source_sha=digest(Path(__file__).read_bytes()),cpu=cpu()-start,wall=time.monotonic()-wall)
    args.output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
