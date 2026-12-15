"""Check the spectral mass bound on an analytic chart or the official block-40 basis."""
import argparse
import gzip
import hashlib
import re
import json
from pathlib import Path
import subprocess
import time

from flint import arb, ctx, fmpz_mat

from bounded_tree import coordinate_suffix_columns, coordinate_suffix_inventory
from compare_external import input_basis
from rotation_cost import check_weights
from rotation_suffix import MASS_SCALE, ceil_div, fourier_masses

HERE = Path(__file__).resolve().parent


def descriptor(form, rows, gram, mode):
    n = len(rows)
    payload = str(n) + "\n" + "\n".join(" ".join(map(str, v)) for v in gram + rows)
    result = subprocess.run([form, mode], input=payload, text=True, capture_output=True, check=True)
    lines = result.stdout.splitlines()
    assert len(lines) == 2*n
    return lines[:n], [list(map(int, line.split())) for line in lines[n:]]


def unit_direction_control(form):
    # The first two vectors have squared length eight. The last projected row
    # is exactly -e_2. Its two earlier coefficients are 3 and 1/2.
    rows = [[2, 2, 0], [2, -2, 0], [7, 5, -1]]
    a = fmpz_mat(rows)
    gram = (a*a.transpose()).tolist()
    payload = "3\n" + "\n".join(" ".join(map(str, row)) for row in gram + rows)
    run = subprocess.run([form, "--directions-tail", "1"], input=payload + "\n2\n",
                         text=True, capture_output=True, check=True)
    data = [list(map(int, line.split())) for line in run.stdout.splitlines()]
    assert len(data) == 6
    # The public descriptor may round a diagonal lower bound down by one.
    assert data[0][0] in (7, 8) and data[1][0] in (7, 8)
    assert data[0][1:] == [0, 3*32768] and data[1][1:] == [16384]
    assert data[2] == [1] and data[-1] == [0, 0, -(1 << 46)]
    return dict(rank=3, diagonal=data[:3], final_normalized_row=data[-1])


def synthetic(n, form, kernel):
    # Row pairs Q(e_j+e_{j+1}), Q(-e_j+e_{j+1}) are orthogonal. Their
    # normalized squared odd-frequency masses are (1 +/- cos(pi*k/n))/n.
    q = 1 << 40
    rows = [[0]*n for _ in range(n)]
    gram = [[0]*n for _ in range(n)]
    for j in range(0, n, 2):
        rows[j][j:j+2] = [q, q]
        rows[j+1][j:j+2] = [-q, q]
        gram[j][j] = gram[j+1][j+1] = 2*q*q
    lines, readings = descriptor(form, rows, gram, "--directions")
    for i, line in enumerate(lines):
        assert list(map(int, line.split())) == [1 << 55] + [0]*(n-1-i)
        for v, a in zip(readings[i], rows[i]):
            if a:
                assert a*v > 0 and 2*(abs(v)-1)**2 < 2**92 < 2*(abs(v)+1)**2
            else:
                assert v == 0
    start = time.monotonic()
    masses = fourier_masses(readings, "fft")
    fft_seconds = time.monotonic() - start
    with ctx.workprec(128):
        for sign, group in ((1, masses[::2]), (-1, masses[1::2])):
            for k, column in zip(range(1, n, 2), zip(*group)):
                exact = (1 + sign*(arb(k)/n).cos_pi()) * MASS_SCALE/n
                assert exact < min(column) and max(column)-2 < exact
    # All true squared lengths are multiples of 2*Q^2. The large diagonal
    # may be rounded down safely, and the origin is the only through-one leaf.
    payload = f"{n} 1 30\n" + "\n".join(lines)
    run = subprocess.run([kernel], input=payload, capture_output=True, check=True, text=True)
    status, nodes, leaves, _ = run.stderr.splitlines()[0].split()
    assert (status, int(nodes), int(leaves)) == ("complete", n+1, 1)
    assert list(map(int, run.stdout.split())) == [0]*n
    return dict(rank=n, input="synthetic orthogonal pairs", gram_diagonal=2*q*q,
                checked_masses=n*n//2, squared_cap=1, nodes=int(nodes), leaves=int(leaves),
                fft_seconds=fft_seconds)


def official(instance, form):
    rows, _, _, digest, basis_hash, index = input_basis(instance)
    assert len(rows) == 256 and index == 1
    a = fmpz_mat(rows)
    _, readings = descriptor(form, rows, (a*a.transpose()).tolist(), "--affine")
    known = json.loads((HERE/"rotation-cost.json").read_text())
    assert known["basis_sha256"] == basis_hash
    results = {}
    for mode in ("grid", "fft"):
        start = time.monotonic()
        table = fourier_masses(readings, mode)
        elapsed = time.monotonic() - start
        mass = max(map(sum, zip(*table[-known["suffix_dimension"]:])))
        limit = ceil_div(known["cap"]*mass, MASS_SCALE)
        peak = check_weights(table, known["weights"])
        results[mode] = dict(suffix_mass_upper_numerator=mass, suffix_squared_cap=limit,
                             maximum_weighted_mass_numerator=peak, mass_seconds=elapsed)
    for key in ("suffix_mass_upper_numerator", "maximum_weighted_mass_numerator"):
        assert results["grid"][key] == known[key]
    assert results["grid"]["suffix_squared_cap"] == known["suffix_cap"]
    return dict(rank=256, input_sha256=digest, basis_sha256=basis_hash, tested_masses=256**2//2,
                suffix_dimension=known["suffix_dimension"], squared_cap=known["cap"], modes=results)


def visited_support(instance, full_basis, receipt):
    """Certify the support of all leaves of the recorded zero-first traversal."""
    from head_two_tails import verify

    digest = lambda b: hashlib.sha256(b).hexdigest()
    trials = json.loads(receipt.read_bytes())["trials"]
    original_hash = digest(instance.read_bytes())
    trial, = [row for row in trials if row["official_sha256"] == original_hash]
    proof = trial["visited_support_certificate"]
    n = trial["rank"]
    assert instance.name == trial["instance"]  # the certificate reads this named cached HNF
    child = receipt.parent / trial["child_checkpoint"]
    checkpoint = receipt.parent / proof["head_two_tails_receipt"]
    assert digest(checkpoint.read_bytes()) == proof["head_two_tails_sha256"]
    assert digest(child.read_bytes()) == trial["sha256_compressed_child"]
    certified = verify(n,instance.parent,child)
    archived = json.loads(checkpoint.read_bytes())["cases"][str(n)]["certificate"]
    for key in ("complete","source_hnf_sha256","child_matrix_sha256","board_cap","checked","excluded",
                "ordered_orbit_inventory_sha256"):
        assert certified[key] == archived[key]
    assert certified["complete"] and certified["source_hnf_sha256"] == original_hash
    assert certified["child_matrix_sha256"] == trial["child_basis_sha256"]
    assert certified["board_cap"] == proof["head_two_tails_verified_squared_cap"] >= trial["official_cap_squared"]

    raw = gzip.decompress(full_basis.read_bytes())
    assert digest(raw) == trial["full_basis_sha256"]
    rows = [list(map(int,re.findall(rb"-?\d+",line))) for line in raw.splitlines()]
    assert len(rows) == n and all(len(row)==n for row in rows)
    runs = proof["depth_histogram_runs_value_and_repetitions"]
    assert all(v >= 0 and m > 0 for v,m in runs) and sum(m for _,m in runs) == n+1
    hist = [v for v,m in runs for _ in range(m)]
    assert hist[0] == 1 and sum(hist) == trial["nodes"]
    # The timeout check occurs on node entry, before the full-depth candidate
    # is emitted. Only the last visited node can account for this difference.
    unemitted = hist[-1]-trial["candidate_leaves"]
    assert unemitted == 0 or (unemitted == 1 and trial["status"]=="timeout" and trial["nodes"]%4096 == 0)
    assert digest(json.dumps(hist,separators=(",",":")).encode()) == trial["histogram_sha256"]
    # Levels 1 through fixed have one visited node. The first node at each
    # of them belongs to the all-zero suffix, which costs zero at the origin.
    fixed = 0
    for count in hist[1:]:
        if count != 1:
            break
        fixed += 1
    assert fixed == trial["single_visit_zero_suffix_positions"]
    stride = n//128
    sites = sorted({j for row in rows[:n-fixed] for j,x in enumerate(row) if j%stride and x})
    assert sites == proof["outside_positions_possible_zero_based"] and len(sites)<=2
    assert trial["verified_nonzero_signed"] == 0
    return dict(rank=n,visited_nodes=trial["nodes"],checked_leaves=trial["candidate_leaves"],
                fixed_zero_suffix=fixed,possible_outside_indices=sites,nonzero_original_words_among_visited_leaves=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("form", type=Path,nargs="?")
    parser.add_argument("kernel", type=Path,nargs="?")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--synthetic", type=int, choices=(16, 512, 1024))
    group.add_argument("--official-256", type=Path)
    group.add_argument("--visited-support",type=Path,nargs=3,metavar=("OFFICIAL_INPUT","FULL_BASIS_GZ","RECEIPT"))
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if args.visited_support:
        if args.form or args.kernel:
            parser.error("--visited-support takes its three data files and no executables")
        print(json.dumps(visited_support(*args.visited_support),indent=2))
        return
    if not args.form or not args.kernel:
        parser.error("supply both the form and kernel executables")
    control = [[2,0,0,0], [0,0,3,0], [6,-1,-1,0], [10,5,15,1]]
    cols, literal = coordinate_suffix_columns(control)
    check = coordinate_suffix_inventory(4,16,cols,literal)
    assert cols == [1,3] and literal == 1 and check["signed_pairs_including_zero"] == 13
    keep = [i for i in range(4) if i not in cols]
    assert abs(fmpz_mat(control).det()) == abs(fmpz_mat([[row[i] for i in keep] for row in control[:2]]).det()) == 6
    signed_unit = unit_direction_control(args.form.resolve())
    if args.synthetic:
        record = synthetic(args.synthetic, args.form.resolve(), args.kernel.resolve())
    else:
        record = official(args.official_256, args.form.resolve())
    record["signed_unit_tail_control"] = signed_unit
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
