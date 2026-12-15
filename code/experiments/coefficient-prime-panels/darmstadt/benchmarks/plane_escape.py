"""Verify matched affine corrections from two native sections of the original ideal."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path

from flint import fmpz_mat, fmpz_poly

from block_sections import checked_input
from cyclic_word_basis import rotation
from native_bkz import unpack

HERE = Path(__file__).resolve().parent
DEGREE = 128


def grade(w):
    return sum(int(v)**2 for v in w)


def membership_tags(w, p, stride):
    # X^stride is scalar over E, so these comprise every signed root translate.
    phi = fmpz_poly([1] + [0]*(DEGREE-1) + [1])
    packets = [fmpz_poly(w[j::stride]) for j in range(stride)]
    tags = []
    for k in range(stride):
        twist = rotation(p, k)
        refs = [fmpz_poly(twist[j::stride]) for j in range(stride)]
        for head in range(stride):
            other = [j for j in range(stride) if j != head]
            anchor = next(j for j in other if refs[j])
            if all((packets[j]*refs[anchor] - packets[anchor]*refs[j]) % phi == 0
                   for j in other):
                tags.append([k, head])
    return tags


def repeated_scores(targets, rows):
    import numpy as np
    from scipy.linalg import qr
    columns = [j for j in range(len(rows[0])) if any(row[j] for row in rows)]
    basis = [[r[j] for j in columns] for r in rows]
    integer_basis = fmpz_mat(basis)
    ortho, upper = qr(np.array(basis, dtype=float).T, mode="economic")
    assert np.all(np.isfinite(upper)) and np.all(np.diag(upper) != 0)
    out = [row[:] for row in targets]
    for _ in range(3):
        projected = np.array([[v[j] for j in columns] for v in out], dtype=float) @ ortho
        coefficients = np.empty_like(projected)
        for j in range(len(basis)-1, -1, -1):
            current = np.rint(projected[:, j]/upper[j, j])
            assert np.all(np.isfinite(current))
            coefficients[:, j] = current
            projected[:, :j+1] -= current[:, None] * upper[:j+1, j]
        changes = fmpz_mat([list(map(int, u)) for u in coefficients]) * integer_basis
        improved = False
        for i, row in enumerate(changes.tolist()):
            w = out[i][:]
            for j, x in zip(columns, row):
                w[j] -= int(x)
            if grade(w) < grade(out[i]):
                out[i] = w
                improved = True
        if not improved:
            break
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rank", type=int, choices=(512, 1024))
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--repeat", action="store_true", help="repeat the complete measured finite QR comparison")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires Python assertions")
    n, stride = args.rank, args.rank//DEGREE
    rec = json.loads(gzip.decompress((HERE/f"plane-escape-{n}.json.gz").read_bytes()))
    P, powers, cap, _, input_hash = checked_input(n, args.cache)
    assert input_hash == rec["original_hash"] and cap == rec["board_cap"]

    def check(w):
        assert len(w) == n and sum(x*y for x,y in zip(w,powers)) % P == 0
        return grade(w)

    def embed(child):
        assert len(child) == DEGREE
        w = [0]*n
        w[::stride] = map(int, child)
        return w

    child_blob = (HERE/f"tower-{n}-child128.fplll.gz").read_bytes()
    assert hashlib.sha256(child_blob).hexdigest() == rec["tower_child_sha256"]
    child = unpack(gzip.decompress(child_blob))
    assert child.nrows() == child.ncols() == DEGREE and abs(child.det()) == P
    pure = [embed(row) for row in child.tolist()]
    basis_blob = (HERE/f"native-bkz-{n}-r256.json.gz").read_bytes()
    assert hashlib.sha256(basis_blob).hexdigest() == rec["working_basis_sha256"]
    source = json.loads(gzip.decompress(basis_blob))
    working = []
    for x,y in zip(source["real"], source["imag"], strict=True):
        working.extend((x+y, [-v for v in y]+x))
    assert len(working) == 256 and all(check(w) > 0 for w in pure + working)
    reference_blob = (HERE/f"native-word-{n}.json").read_bytes()
    assert hashlib.sha256(reference_blob).hexdigest() == rec["reference_p_sha256"]
    p = json.loads(reference_blob)["best_word"]
    assert check(p) == rec["global_comparator_squared"]
    phi = fmpz_poly([1] + [0]*(DEGREE-1) + [1])
    reference_packets = [fmpz_poly(p[j::stride]) for j in range(stride)]
    anchor = next(j for j in range(1, stride) if reference_packets[j])
    in_head_zero_plane = all(all((fmpz_poly(w[j::stride])*reference_packets[anchor]
        - fmpz_poly(w[anchor::stride])*reference_packets[j]) % phi == 0 for j in range(1, stride))
        for w in working)
    assert in_head_zero_plane == rec["working_basis_in_p_head0"] == (n == 1024)

    unit = {}
    for j, h in rec["unit_heads"].items():
        w = embed(h)
        w[int(j)] = 1
        assert check(w) > 0
        unit[int(j)] = w
    pairs = ((1,4),(1,5),(4,5)) if n == 1024 else ((2,2),)
    shifts = (0,1,7,17,31,63) if n == 1024 else (1,7,17,31,63)
    labels = [[u,v,k,side] for u,v in pairs for k in shifts for side in (-1,1)]
    assert labels == rec["target_labels"]
    targets = [[a+side*b for a,b in zip(unit[u], rotation(unit[v], k*stride))]
               for u,v,k,side in labels]
    assert list(map(check, targets)) == rec["initial"]
    comparison = rec["pure_squared"], rec["working_squared"]
    assert rec["wins"] == sum(y < x for x,y in zip(*comparison))

    for name, basis, winner, label, recorded in (
        ("pure", pure, rec["best"]["pure"], rec["best"]["pure"]["label"], comparison[0]),
        ("working", working, rec["best"]["working"], rec["best"]["working"]["label"], comparison[1]),
        ("same-target pure", pure, rec["pure_on_winning_working_target"], rec["best"]["working"]["label"], comparison[0])):
        i = labels.index(label)
        coefficients = winner["integer_subtraction_coefficients"]
        assert len(coefficients) == len(basis)
        change = (fmpz_mat([coefficients])*fmpz_mat(basis)).tolist()[0]
        w = [x-int(y) for x,y in zip(targets[i],change)]
        assert w == winner["word"] and check(w) == recorded[i] == winner["grade"]
        if name in ("pure","working"):
            assert recorded[i] == min(recorded)
            assert membership_tags(w,p,stride) == winner["plane_memberships"] == []

    if args.repeat:
        # Use the measured one-thread setting wherever the BLAS implementation supports it.
        for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
            os.environ[key] = "1"
        for name,basis,recorded in (("pure",pure,comparison[0]),("working",working,comparison[1])):
            words = repeated_scores(targets,basis)
            assert list(map(check,words)) == recorded, "different proposals under this QR implementation"
            if name == "working":
                assert [membership_tags(w,p,stride) for w in words] == rec["working_target_plane_memberships"]
                assert all(not tags for tags in rec["working_target_plane_memberships"])
    print(json.dumps(dict(rank=n, targets=len(labels), measured_strict_wins=rec["wins"],
                          verified_best=rec["best"]["working"]["grade"],
                          reference_squared=grade(p), outside_all_rotations=True,
                          repeated_all_scores=args.repeat)))


if __name__ == "__main__":
    main()
