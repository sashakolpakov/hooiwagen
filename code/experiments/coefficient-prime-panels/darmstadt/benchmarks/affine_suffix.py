"""Replay necessary projected-ball tests on the recorded Gauraha cosets."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from flint import fmpz_mat

BENCHMARKS = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCHMARKS.parent))
from cofactors import original_prime
from count_panel import numbers
from public_words import RECORDS

PACKING_CAP = 31_360_003
EARLIER_CAP = 33_499_932
COUNT = 164_608

def rotations(word):
    for _ in word:
        yield word
        word = [-word[-1], *word[:-1]]

def translations():
    for i in range(768):
        yield (i, -1, 0)
    for start, stop, partner_start, partner_stop in [(0, 128, 128, 256), (0, 256, 256, 512)]:
        for i in range(start, stop):
            for j in range(partner_start, partner_stop):
                yield (i, j, 1)
                yield (i, j, -1)

def read_inputs(instance, words):
    prime, root = original_prime(instance)
    powers = [pow(root, j, prime) for j in range(256)]
    banks = []
    for grade, digest in RECORDS.values():
        word = json.loads((words / f"word-{grade}.json").read_text())
        encoded = json.dumps(word, separators=(",", ":")).encode()
        assert hashlib.sha256(encoded).hexdigest() == digest
        assert len(word) == 256 and sum(x*x for x in word) == grade
        banks.append(list(rotations(word)))
    x, y, jia = banks
    with gzip.open(BENCHMARKS.parent / "hnf-bkz40.fplll.gz", "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == "b8275be7fff34a23a1e50f74314e938a8ab54c5a4ef275b28b310d9cea91d612"
    basis = [numbers(line) for line in raw.splitlines() if numbers(line)]
    assert len(basis) == 256 and abs(int(fmpz_mat(basis).det())) == prime
    rows = [v for pair in zip(x[:128], y[:128]) for v in pair]
    # The final copy of x is a zero-coset control and is never scheduled.
    atoms = x[128:] + y[128:] + jia + basis + [x[0]]
    assert all(len(v) == 256 and sum(a*b for a, b in zip(v, powers)) % prime == 0 for v in rows+atoms)
    return fmpz_mat(rows), atoms, prime

def check_cosets(rows, atoms, prime, recipes):
    # A w = h e_last and gcd(h,w)=1 gives an exact character of order h.
    rhs = fmpz_mat(256, 1, [0]*255 + [1])
    col = rows.solve(rhs)
    h = math.lcm(*(int(col[i, 0].denominator) for i in range(256)))
    w = [int(col[i, 0]*h) for i in range(256)]
    assert rows*fmpz_mat(256, 1, w) == h*rhs and math.gcd(h, *w) == 1
    assert h == abs(int(rows.det())) and h % prime == 0
    values = [sum(a*b for a, b in zip(v, w)) % h for v in atoms]
    assert values[-1] == 0 and all(v % prime == 0 for v in values)
    mod = h // prime
    unused = [math.gcd(val // prime, mod) for val in values[:256]]
    assert unused[0] == unused[128] == 1
    assert unused[:128].count(1) == 122 and unused[128:].count(1) == 119
    labels = [(values[i] + (sign*values[j] if j >= 0 else 0)) % h for i, j, sign in recipes]
    distinct = set(labels)
    assert all(labels) and len(distinct) == len(labels) == COUNT
    assert distinct.isdisjoint((-value) % h for value in labels)
    return h//prime

def lines(rows):
    return "\n".join(" ".join(map(str, row)) for row in rows)

def descriptor(helper, rows, atoms, recipes):
    gram = rows*rows.transpose()
    assert max(abs(x) for x in gram) < 2**57
    payload = f"256\n{lines(gram.tolist())}\n{lines(rows.tolist())}\n"
    command = [str(helper.resolve()), "--affine"]
    run = subprocess.run(command, input=payload, text=True, capture_output=True, check=True)
    form = run.stdout.splitlines()
    assert len(form) == 512
    readings = fmpz_mat([list(map(int, row.split())) for row in form[256:]])
    # Each row approximates 2^46 times an orthonormal row divided by its GS
    # length. A lower bound on its norm gives an upper bound on that length.
    last_48_upper = []
    for row in readings.tolist()[-48:]:
        den = sum(max(0, abs(int(v))-1)**2 for v in row)
        assert den > 0
        last_48_upper.append(-(-(1 << 92) // den))
    assert sum(last_48_upper) == 4_206_689_574
    assert sum(last_48_upper) <= 12**2 * PACKING_CAP
    raw_offsets = (readings * fmpz_mat(atoms).transpose()).transpose()
    offsets = [[(int(v)+2**18)//2**19 for v in row] for row in raw_offsets.tolist()]
    # The 2^46 readings err by <1 unit. At most two atom offsets, each
    # rounded at 2^27, are combined before the final rounding at 2^15.
    assert 2*max(sum(map(abs, v)) for v in atoms) < 2**28
    # Fixed header reproduces the original input; command-line options set the trial limits.
    return ("256 33499932 900 769\n" + "\n".join(form[:256]) + "\n" + lines(offsets)
            + f"\n{len(recipes)}\n" + lines(recipes) + "\n").encode()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("words", type=Path, help="authenticated directory from public_words.py")
    parser.add_argument("form", type=Path, help="compiled bounded_form.c")
    parser.add_argument("kernel", type=Path, help="compiled affine_suffix.cpp")
    parser.add_argument("--depth", type=int, default=48)
    parser.add_argument("--cap", type=int, default=PACKING_CAP)
    parser.add_argument("--count", type=int, default=COUNT)
    parser.add_argument("--seconds", type=int, default=1800)
    args = parser.parse_args()
    if not __debug__ or not (1 <= args.depth <= 256 and 1 <= args.cap <= EARLIER_CAP
                            and 1 <= args.count <= COUNT and args.seconds > 0):
        parser.error("Enable assertions and choose a valid depth, cap, count and time limit")
    started = time.monotonic()
    rows, atoms, prime = read_inputs(args.instance, args.words)
    recipes = list(translations())
    index = check_cosets(rows, atoms, prime, recipes)
    data = descriptor(args.form, rows, atoms, recipes)
    projected_class_floor = -(-index // 12**48)
    assert projected_class_floor > 2**840
    command = [str(args.kernel.resolve()), *map(str, (args.depth, args.cap, args.count, args.seconds))]
    before_search = time.monotonic()
    run = subprocess.run(command, input=data, capture_output=True, check=True, timeout=args.seconds+150)
    output = run.stdout.decode().splitlines()
    tag, done, passed, nodes, seconds, status = output[-1].split()
    done, passed = int(done), int(passed)
    surviving = [int(line.split()[1]) for line in output[:-1]]
    assert tag == "END" and status in ("complete", "timeout") and 0 <= done <= args.count
    assert all(line.startswith("S ") for line in output[:-1])
    assert len(set(surviving)) == len(surviving) == passed and all(0 <= i < done for i in surviving)
    assert status != "complete" or done == args.count
    print(json.dumps(dict(status=status, depth=args.depth, cap=args.cap, checked=done, excluded=done-passed,
                          unresolved_projected_candidates=surviving, untested=args.count-done,
                          excluded_including_negatives=2*(done-passed),
                          section_index=str(index), individual_generators_of_quotient=241, last_48_sum_gs_upper=4206689574,
                          last_48_projected_coset_lower_at_packing_cap=str(projected_class_floor),
                          nodes=int(nodes), kernel_wall_seconds=float(seconds),
                          setup_wall_seconds=before_search-started, total_wall_seconds=time.monotonic()-started,
                          descriptor_sha256=hashlib.sha256(data).hexdigest()), indent=2))

if __name__ == "__main__":
    main()
