"""Construct a mixed-rotation basis of the original rank-256 ideal and test one flatter reduction."""
import argparse
import gzip
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from time import monotonic

from flint import ctx, fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from affine_suffix import rotations
from cofactors import INPUT_DIGEST, original_prime
from compare_external import digest, installed, integers, run_child
from public_words import RECORDS
from triangular_bound import GSO_SCALE, certify, theta_products

CAP = 31_360_003


def norm(row):
    return sum(x*x for x in row)


def make_pivot(rows, t, prime, powers):
    matrix = fmpz_mat(rows)
    index, rem = divmod(abs(int(matrix.det())), prime)
    assert index > 1 and index % 2 and not rem
    coeff = matrix.transpose().solve(fmpz_mat([t]).transpose())
    assert all(index % int(x.denominator) == 0 for x in coeff)
    a = [int(x * index) for x in coeff]
    assert math.gcd(*a, index) == 1 and fmpz_mat([a])*matrix == index*fmpz_mat([t])

    positions = [j for j, x in enumerate(a) if math.gcd(x, index) == 1]
    if not positions:
        raise ValueError("No individual pivot is invertible modulo the index")
    centered = []
    for j in positions:
        inv = pow(a[j], -1, index)
        b = [(x*inv + index//2) % index - index//2 for x in a]
        assert b[j] == 1
        centered.append(b)
    candidates = []
    for numerator in (fmpz_mat(centered)*matrix).tolist():
        assert all(x % index == 0 for x in numerator)
        word = [int(x)//index for x in numerator]
        assert sum(x*y for x, y in zip(word, powers)) % prime == 0
        candidates.append(word)
    grades = list(map(norm, candidates))
    i = min(range(len(positions)), key=lambda k: (grades[k], positions[k]))
    j = positions[i]
    basis = rows.copy()
    basis[j] = candidates[i]
    assert abs(int(fmpz_mat(basis).det())) == prime
    return basis, dict(mixed_index=index, eligible_positions=positions, pivot_squared_norms=grades,
                       replaced_position=j, extra_word=candidates[i], extra_squared_norm=grades[i],
                       best_input_squared_norm=min(map(norm, basis)))


def encode(rows):
    return ("[" + "\n".join("[" + " ".join(map(str, r)) + "]" for r in rows) + "]\n").encode()


def initial_price(rows, prime, helper):
    """Use the common grid on the first 255 GSO squares, and an exact Gram determinant ratio on the last."""
    started = monotonic()
    matrix = fmpz_mat(rows)
    assert abs(int(matrix.det())) == prime
    gram = (matrix*matrix.transpose()).tolist()
    assert all(abs(x) < 2**60 for row in gram for x in row)
    leading_det = int(fmpz_mat([row[:-1] for row in gram[:-1]]).det())
    assert leading_det > 0
    # A final orthogonal unit vector leaves the leading Cholesky block unchanged.
    for row in gram:
        row[-1] = 0
    gram[-1] = [0]*255 + [1]
    text = "\n".join(" ".join(map(str, row)) for row in gram)
    run = subprocess.run([helper], input=text, capture_output=True, text=True, check=True)
    lower = list(map(int, run.stdout.split()))
    assert len(lower) == 256 and min(lower) > 0
    numerator = prime**2
    scale = 1 << max(10, leading_det.bit_length() - numerator.bit_length() + 32)
    lengths = [q * (scale//GSO_SCALE) for q in lower[:-1]] + [numerator*scale//leading_det]
    assert lengths[-1] > 0
    bounds = theta_products(lengths, scale, CAP)
    return dict(cap=CAP, **bounds, leading_gso_grid=GSO_SCALE, leading_cholesky_precision_bits=int(run.stderr),
                final_squared_gso_numerator=numerator, final_squared_gso_denominator=leading_det,
                price_wall_seconds=monotonic()-started)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("words", type=Path, help="directory saved by public_words.py")
    parser.add_argument("--output-dir", type=Path, required=True, help="fresh directory for bases and results")
    parser.add_argument("--flatter", help="optional flatter executable")
    parser.add_argument("--seconds", type=float, default=1200, help="flatter wall limit")
    parser.add_argument("--theta-helper", type=Path, help="compiled triangular_cholesky for pre/post bounds")
    args = parser.parse_args()
    if not __debug__ or not math.isfinite(args.seconds) or args.seconds <= 0:
        parser.error("Assertions must be enabled and the wall limit must be positive and finite")
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    _, toy = make_pivot([[1, 1], [0, 5]], [1, 0], 1, [1, 0])
    assert toy["eligible_positions"] == [1] and toy["extra_word"] == [0, 1]
    started = monotonic()
    prime, root = original_prime(args.instance)
    powers = [pow(root, j, prime) for j in range(256)]
    banks = []
    for grade, word_hash in RECORDS.values():
        if grade not in (601161490, 655135883):
            continue
        word = json.loads((args.words / f"word-{grade}.json").read_text())
        assert digest(json.dumps(word, separators=(",", ":")).encode()) == word_hash
        assert len(word) == 256 and norm(word) == grade
        banks.append(list(rotations(word)))
    x, y = banks
    rows = [row for pair in zip(x[:128], y[:128]) for row in pair]
    assert all(sum(a*b for a,b in zip(row,powers)) % prime == 0 for row in rows + [x[128]])
    basis, report = make_pivot(rows, x[128], prime, powers)
    data = encode(basis)
    infile = output / "input.fplll"
    infile.write_bytes(data)
    report.update(official_sha256=INPUT_DIGEST, input_basis_sha256=digest(data),
                  determinant=prime, setup_wall_seconds=monotonic()-started,
                  feasible_word=basis[min(range(256), key=lambda i: norm(basis[i]))])
    result_path = output / "result.json"
    result_path.write_text(json.dumps(report, indent=2) + "\n")
    ctx.prec = 128
    if args.theta_helper:
        report["before_theta"] = initial_price(basis, prime, args.theta_helper.resolve())
        result_path.write_text(json.dumps(report, indent=2) + "\n")
    if args.flatter:
        exe = installed(args.flatter)
        os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        run = run_child([exe, str(infile)], output, args.seconds)
        report["flatter"] = dict(**run, allowance_seconds=args.seconds, executable_sha256=digest(Path(exe).read_bytes()))
        raw = (output / "stdout.txt").read_bytes()
        # On interruption only complete bracketed rows can carry a word.
        reduced = [integers(s) for s in re.findall(rb"\[([^\[\]]+)\]", raw)]
        assert all(len(row) == 256 and any(row) for row in reduced)
        assert all(sum(a*b for a,b in zip(row,powers)) % prime == 0 for row in reduced)
        report["flatter"]["returned_row_count"] = len(reduced)
        if reduced:
            best_returned = min(reduced, key=norm)
            report["flatter"]["best_returned_squared_norm"] = norm(best_returned)
            if norm(best_returned) < norm(report["feasible_word"]):
                report["feasible_word"] = best_returned
        if not run["timed_out"]:
            if run["returncode"] != 0:
                raise RuntimeError(f"flatter failed; see {output / 'stderr.txt'}")
            assert len(reduced) == 256 and abs(int(fmpz_mat(reduced).det())) == prime
            reduced_file = output / "basis-out.fplll.gz"
            reduced_file.write_bytes(gzip.compress(raw, mtime=0))
            words = {tuple(v) for v in basis} | {tuple(-a for a in v) for v in basis}
            submitted = {tuple(v) for v in x+y} | {tuple(-a for a in v) for v in x+y}
            grades = list(map(norm, reduced))
            best = min(grades)
            report["flatter"].update(basis_sha256=digest(raw), best_squared_norm=best,
                                     best_word=reduced[grades.index(best)], row_grades=grades,
                                     changed_rows_up_to_sign=sum(tuple(v) not in words for v in reduced),
                                     best_outside_xy_orbits=min((g for g, v in zip(grades, reduced)
                                                                 if tuple(v) not in submitted), default=None))
            if args.theta_helper:
                report["after_theta"] = certify(args.instance, reduced_file, args.theta_helper.resolve(), CAP)
    # The best authenticated input witness remains available after a time limit.
    report["best_verified_squared_norm"] = norm(report["feasible_word"])
    assert sum(a*b for a,b in zip(report["feasible_word"],powers)) % prime == 0
    result_path.write_text(json.dumps(report, indent=2) + "\n")
    print(result_path)


if __name__ == "__main__":
    main()
