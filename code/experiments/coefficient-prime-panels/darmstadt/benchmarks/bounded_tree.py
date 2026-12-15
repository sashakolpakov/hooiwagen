"""Audit a time-limited count in the original lattice or a specified rotation section."""
import argparse
import gzip
import hashlib
import json
import math
import resource
import subprocess
import sys
import time
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from count_panel import numbers

INPUTS = {
    16: "c1b428171dacd7306a2ae19e99d574fc89e30707ad439eab5032e7db2c3c03ea",
    128: "3eb868c277a23481ab377022b66f3773ac9e61b143230db5eabeabc5e25e62ff",
    256: "c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71",
    512: "3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf",
    1024: "f9d90473ab874961eb5c6c9160c055373044f018f6365485892df66bca380440",
}


def basis_rows(args, original):
    n = len(original)
    if args.basis is not None:
        data = args.basis.read_bytes()
        if data.startswith(b"\x1f\x8b"):
            data = gzip.decompress(data)
        rows = [numbers(line) for line in data.splitlines() if line.strip(b" \t[]")]
        if len(rows) != n or any(len(row) != n for row in rows):
            raise ValueError(f"Expected a full {n}-by-{n} integer basis, one row per line")
        return rows
    if args.words is not None:
        if not 1 <= args.window <= n // len(args.grades):
            raise ValueError(f"Section rank must be between 1 and {n}")
        words = []
        for grade in args.grades:
            v = json.loads((args.words / f"word-{grade}.json").read_text())
            assert len(v) == n and sum(x*x for x in v) == grade
            words.append(v)
        rows = []
        for _ in range(args.window):
            rows.extend(words)
            words = [[-v[-1], *v[:-1]] for v in words]
        return rows
    if n == 16:
        return [[int(y) for y in row] for row in fmpz_mat(original).lll().tolist()]
    if n != 256:
        raise ValueError(f"Supply --basis for the full rank-{n} search or --words for a section")
    with gzip.open(HERE.parent / "hnf-bkz40.fplll.gz", "rb") as f:
        data = f.read()
    assert hashlib.sha256(data).hexdigest() == "b8275be7fff34a23a1e50f74314e938a8ab54c5a4ef275b28b310d9cea91d612"
    return [numbers(line) for line in data.splitlines() if numbers(line)]


def saturate_two(rows, section_index):
    """Lift a basis of the left mod-two kernel until the residual index is odd."""
    initial_index = section_index
    rounds = []
    while section_index % 2 == 0:
        pivots = {}
        replacements = {}
        for i, row in enumerate(rows):
            residue = sum((x % 2) << j for j, x in enumerate(row))
            combination = 1 << i
            while residue:
                column = residue.bit_length() - 1
                if column not in pivots:
                    pivots[column] = (residue, combination)
                    break
                saved_row, saved_combination = pivots[column]
                residue ^= saved_row
                combination ^= saved_combination
            else:
                # The last participating row is i. Twice its replacement recovers
                # that row modulo earlier rows, so the new lattice contains the old.
                participating = [rows[j] for j in range(i + 1) if (combination >> j) & 1]
                numerator = [sum(entries) for entries in zip(*participating)]
                assert all(x % 2 == 0 for x in numerator)
                replacements[i] = [x // 2 for x in numerator]
        assert replacements
        section_index, remainder = divmod(section_index, 2**len(replacements))
        assert not remainder
        rows = [replacements.get(i, row) for i, row in enumerate(rows)]
        rounds.append(sorted(replacements))
    return rows, dict(original_index=initial_index, residual_index=section_index,
                      index_gain=initial_index//section_index, replacement_positions=rounds)


def coordinate_suffix_columns(rows):
    """Return the checked signed unit-triangular pivot columns, in row order."""
    n = len(rows)
    pivots = {}
    singletons = set()
    for j, column in enumerate(zip(*rows)):
        entries = ((i, x) for i, x in enumerate(column) if x)
        i, x = next(entries, (-1, 0))
        if abs(x) == 1:
            pivots[i] = j
            if next(entries, None) is None:
                singletons.add(i)

    def trailing_size(indices):
        d = 0
        while d < n and n - 1 - d in indices:
            d += 1
        return d

    d = trailing_size(pivots)
    cols = [pivots[i] for i in range(n-d, n)]
    assert len(set(cols)) == d
    assert all(abs(rows[i][col]) == 1 and all(row[col] == 0 for row in rows[:i])
               for i, col in zip(range(n-d, n), cols))
    return cols, trailing_size(singletons)


def coordinate_suffix_inventory(n, cap, cols, singleton_dimension):
    d = len(cols)
    result = {"dimension": d, "literal_singleton_dimension": singleton_dimension}
    if d:
        # Complete rank was checked by the caller. Earlier rows fill the
        # complementary coordinate space. The triangular pivot block T
        # has diagonal +/-1, so its ordered GS directions are signed axes.
        # Its physical suffix is y=zT: every integer y has exactly one
        # coefficient tuple z, and each tail of y uses only the tail of z.
        bound = math.isqrt(cap // n)
        pairs = ((2*bound + 1)**d + 1) // 2
        result.update(physical_coordinate_bound=bound, signed_pairs_including_zero=pairs)
        if pairs > 1:
            result["strictly_more_than_power_of_two"] = (pairs - 1).bit_length() - 1
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("form", type=Path, help="compiled bounded_form.c")
    parser.add_argument("kernel", type=Path, help="compiled bounded_tree.cpp")
    parser.add_argument("--seconds", type=int, required=True, help="wall limit for the tree walk")
    parser.add_argument("--cap", type=int, required=True, help="squared physical radius")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--words", type=Path, help="directory of original word-GRADE.json files")
    source.add_argument("--basis", type=Path, help="full integer row basis as plain text or gzip, checked against the HNF")
    parser.add_argument("--grades", nargs="+", type=int, default=[601161490, 655135883])
    parser.add_argument("--window", type=int, default=0, help="number of consecutive shifts per word")
    parser.add_argument("--saturate-two", action="store_true",
                        help="enlarge one full rotation lattice by its entire 2-primary quotient inside the original ideal")
    parser.add_argument("--orbit-suffix", action="store_true",
                        help="certify a Fourier projection bound on the full ideal and rotate all returned words")
    parser.add_argument("--orbit-weights", type=Path,
                        help="rational weights to certify against this basis before searching and restoring rotations")
    parser.add_argument("--fourier-backend", choices=("auto", "grid", "fft"), default="auto",
                        help="orbit mass certificate; auto retains the fixed grid through rank 256")
    args = parser.parse_args()
    if args.orbit_suffix and args.orbit_weights:
        parser.error("choose one rotation test")
    orbit_test = args.orbit_suffix or args.orbit_weights is not None
    if orbit_test and (args.words is not None or args.cap <= 0):
        parser.error("rotation tests require the full challenge ideal and a positive squared radius")
    if not __debug__ or (args.words is None) != (args.window == 0):
        raise ValueError("Enable assertions and supply both --words and --window for a section")

    start = time.monotonic()
    raw = args.instance.read_bytes()
    lines = raw.splitlines()
    n, conductor, seed = numbers(lines[-2])
    assert n in INPUTS and conductor == 2*n and seed == 0
    if n > 256 and args.basis is None:
        parser.error(f"rank {n} requires a supplied full --basis checked against the original ideal")
    if args.saturate_two and (args.words is None or len(args.grades) != 1 or args.window != n):
        parser.error(f"--saturate-two needs one --grades entry, --words and --window {n}")
    assert hashlib.sha256(raw).hexdigest() == INPUTS[n]
    original = [numbers(r) for r in lines[:n]]
    index = original[0][0]
    root = -original[1][0] % index
    powers = [pow(root, j, index) for j in range(n)]
    assert pow(root, n, index) == index - 1
    assert all(row == [index if i == 0 else -powers[i] % index] +
               [int(j == i) for j in range(1, n)] for i, row in enumerate(original))
    rows = basis_rows(args, original)
    assert all(len(r) == n and sum(x*y for x,y in zip(r, powers)) % index == 0 for r in rows)
    matrix = fmpz_mat(rows)
    section_index = None
    pivot_cols, singleton_dimension = (coordinate_suffix_columns(rows) if n > 256 else ([], 0))
    if len(rows) == n:
        if pivot_cols:
            # The selected trailing block is triangular of determinant +/-1,
            # and all its columns vanish on the earlier rows.
            occupied = set(pivot_cols)
            keep = [j for j in range(n) if j not in occupied]
            core = fmpz_mat([[row[j] for j in keep] for row in rows[:len(keep)]])
            determinant = abs(int(core.det())) if keep else 1
        else:
            determinant = abs(int(matrix.det()))
        section_index, remainder = divmod(determinant, index)
        assert not remainder and section_index > 0
    if args.words is None:
        assert section_index == 1

    saturation = {}
    full_rotation = args.words is not None and len(args.grades) == 1 and args.window == n
    if full_rotation:
        orbit = {tuple(r) for r in rows} | {tuple(-x for x in r) for r in rows}
    if args.saturate_two:
        rows, details = saturate_two(rows, section_index)
        assert all(sum(x*y for x,y in zip(r,powers)) % index == 0 for r in rows)
        matrix = fmpz_mat(rows)
        section_index, remainder = divmod(abs(int(matrix.det())), index)
        assert not remainder and section_index == details["residual_index"] and section_index % 2
        saturation["two_primary_saturation"] = details

    gram = (matrix * matrix.transpose()).tolist()
    payload = str(len(rows)) + "\n" + "\n".join(" ".join(map(str,r)) for r in gram)
    form_args = [args.form.resolve()]
    kernel_args = [args.kernel.resolve()]
    orbit_record = {}
    axis_inventory = None
    if orbit_test and n > 256:
        axis_inventory = coordinate_suffix_inventory(n, args.cap, pivot_cols, singleton_dimension)
        print("Verified coordinate suffix " + json.dumps(axis_inventory), file=sys.stderr, flush=True)
    if orbit_test:
        payload += "\n" + "\n".join(" ".join(map(str, r)) for r in rows)
        # A rotation certificate needs the direction only. On large bases
        # this keeps huge GS lengths from erasing an otherwise resolvable row.
        if pivot_cols:
            form_args.extend(["--directions-tail", str(len(pivot_cols))])
            payload += "\n" + " ".join(map(str, pivot_cols))
        else:
            form_args.append("--directions" if n > 256 else "--affine")
    form = subprocess.run(form_args, input=payload, capture_output=True, text=True)
    if form.returncode:
        raise RuntimeError(f"form certificate failed (exit {form.returncode}): {form.stderr.strip()}")
    form_text = form.stdout
    if orbit_test:
        from rotation_suffix import MASS_SCALE, select_suffix, suffix_caps
        parts = form_text.splitlines()
        assert len(parts) == 2*n
        form_text = "\n".join(parts[:n]) + "\n"
        readings = [list(map(int, line.split())) for line in parts[n:]]
        assert all(len(row) == n for row in readings)
        weights = [int(line.split()[0]) for line in parts[:n]]
        backend = args.fourier_backend
        if args.orbit_suffix:
            s, mass, subcap = select_suffix(suffix_caps(readings, args.cap, backend), weights, args.cap)
            kernel_args.extend([str(s), str(subcap)])
            orbit_record = dict(suffix_dimension=s, mass_upper_numerator=mass,
                                mass_upper_denominator=MASS_SCALE, suffix_squared_cap=subcap)
            print(f"Certified orbit test: last {s} directions, squared cap {subcap}", file=sys.stderr, flush=True)
        else:
            from rotation_cost import SCALE, check_weights
            from rotation_suffix import fourier_masses
            fit = json.loads(args.orbit_weights.read_text())
            assert fit["weight_scale"] == SCALE
            numerators = fit["weights"]
            peak = check_weights(fourier_masses(readings, backend), numerators)
            # A smaller certified lower weight only enlarges the tree.
            weighted = [min(1 << 55, int(a)*b//SCALE) for a,b in zip(weights,numerators)]
            assert min(weighted) >= 1
            form_text = "\n".join(f"{w} {line.partition(' ')[2]}" for w,line in zip(weighted,parts))+"\n"
            orbit_record = dict(maximum_weighted_mass_numerator=peak,
                                weighted_mass_denominator=SCALE*MASS_SCALE,
                                weight_receipt_sha256=hashlib.sha256(args.orbit_weights.read_bytes()).hexdigest())
            print("Verified all Fourier inequalities for the weighted orbit search", file=sys.stderr, flush=True)
        if axis_inventory is not None:
            orbit_record["coordinate_suffix_inventory"] = axis_inventory
        if n > 256 or backend != "auto":
            orbit_record["fourier_backend"] = ("fft" if n > 256 else "grid") if backend == "auto" else backend
    descriptor = f"{len(rows)} {args.cap} {args.seconds}\n" + form_text
    cpu_start = resource.getrusage(resource.RUSAGE_CHILDREN)
    tree_start = time.monotonic()
    if n > 256:
        # A timed walk may emit many relaxed leaves. Spool their coefficient
        # vectors so replay uses memory proportional to one leaf and its basis.
        import tempfile
        candidates_file = tempfile.TemporaryFile(mode="w+t")
        run = subprocess.run(kernel_args, input=descriptor, stdout=candidates_file, stderr=subprocess.PIPE,
                             text=True, check=True, timeout=args.seconds+120)
        candidates_file.seek(0)
        candidates = candidates_file
    else:
        run = subprocess.run(kernel_args, input=descriptor, capture_output=True,
                             text=True, check=True, timeout=args.seconds+120)
        candidates = run.stdout.splitlines()
    done = time.monotonic()
    cpu_end = resource.getrusage(resource.RUSAGE_CHILDREN)
    status, nodes, leaves, wall = run.stderr.splitlines()[0].split()
    histogram = list(map(int,run.stderr.splitlines()[1].split()))
    assert status in ("timeout","complete") and len(histogram) == len(rows)+1 and sum(histogram) == int(nodes)
    signed = set()
    checked_leaves = 0
    if n > 256:
        print(f"Kernel {status} at {nodes} nodes, {leaves} candidate leaves, {wall} seconds; checking original coordinates",
              file=sys.stderr, flush=True)
        columns = sorted(range(n), key=lambda j: max(abs(r[j]) for r in rows), reverse=True)
    for line in candidates:
        checked_leaves += 1
        c = list(map(int,line.split()))
        assert len(c) == len(rows)
        if n > 256:
            # Membership follows already from the verified integral basis.
            # A partial sum of physical coordinate squares above B excludes
            # the original leaf exactly, even after its remaining coordinates.
            active = [(a,rows[i]) for i,a in enumerate(c) if a]
            if not active:
                continue
            physical = [0]*n
            grade = 0
            for j in columns:
                value = sum(a*r[j] for a,r in active)
                physical[j] = value
                grade += value*value
                if grade > args.cap:
                    break
            if grade > args.cap:
                continue
            v = tuple(physical)
        else:
            v = tuple(map(int, (fmpz_mat([c])*matrix).tolist()[0]))
        assert sum(x*y for x,y in zip(v,powers)) % index == 0
        if 0 < sum(x*x for x in v) <= args.cap:
            signed.add(v)
            signed.add(tuple(-x for x in v))
    assert checked_leaves == int(leaves)
    if n > 256:
        candidates_file.close()
    if orbit_test:
        orbit_record["signed_count_before_rotations"] = len(signed)
        for word in tuple(signed):
            for _ in range(n):
                word = (-word[-1], *word[:-1])
                signed.add(word)
    if n == 16 and args.cap == 1711513 and status == "complete":
        with gzip.open(HERE.parent / "shortest-vectors.json.gz","rt") as f:
            reference = json.load(f)["instances"]["darmstadt-rank16-seed0"]["vectors"]
        assert signed == {tuple(v) for v in reference}
    if full_rotation:
        saturation["matches_signed_generator_orbit"] = signed == orbit
    encoded = json.dumps(sorted(signed), separators=(",", ":")).encode()
    print(json.dumps(dict(**saturation, **orbit_record, rank=len(rows), ambient_rank=n, cap=args.cap, status=status, nodes=int(nodes),
                          leaves=int(leaves), signed_count=len(signed), verified_words=sorted(signed),
                          signed_set_sha256=hashlib.sha256(encoded).hexdigest(),
                          full_rank_section_index=section_index, squared_norms=sorted({sum(x*x for x in v) for v in signed}),
                          nodes_by_depth=histogram, descriptor_sha256=hashlib.sha256(descriptor.encode()).hexdigest(),
                          setup_seconds=tree_start-start, kernel_seconds=float(wall), process_seconds=done-tree_start,
                          cpu_seconds=(cpu_end.ru_utime+cpu_end.ru_stime)-(cpu_start.ru_utime+cpu_start.ru_stime),
                          total_seconds=time.monotonic()-start),indent=2))


if __name__ == "__main__":
    main()
