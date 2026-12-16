"""Replay four closed H48-plus-two-tail-coordinate unions, from signed inputs."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import tarfile
import tempfile
import time
from math import isqrt
from flint import fmpz_mat, nmod_mat
from verify import GOLDEN_INPUTS, organizer, require, sha

HERE = Path(__file__).resolve().parent
FIXTURE_SHA = "a63541d65223a25eac7df2312ce8a462dd502cedd340e6932433c5e40b27e14d"
MATRIX_SHA = "3587ef8129defb058a672f265dfba7107930aeea4c2dd9ea161609161b29c44d"
KERNEL_SHA = "9cea471c03eb0031713bd9ce0204e38d3d28cf0b8c5b48bbc8d49405085b390e"
SCALE = 1024


def clock():
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + child.ru_utime + child.ru_stime


def integer_rows(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def hnf_membership(word, prime, powers):
    require(len(word) == 512, "Wrong physical dimension")
    # Recompose the full row-HNF: a0*(P,0,...) + sum_i>0 word_i*((-r^i mod P),e_i).
    first = sum(a * ((-p) % prime) for a, p in zip(word[1:], powers[1:]))
    multiple, remainder = divmod(word[0] - first, prime)
    require(remainder == 0 and multiple * prime + first == word[0], "HNF recomposition failed")
    require(sum(a * p for a, p in zip(word, powers)) % prime == 0, "Evaluation failed")


def load_fixture(archive, seed):
    fetch = lambda name: archive.extractfile(f"512-{seed}/" + name).read()
    raw = gzip.decompress(fetch("source.gz"))
    record_raw = fetch("record.json")
    rows, record = json.loads(raw), json.loads(record_raw)
    cfg = json.loads(fetch("initial.json"))
    prime, root = int(cfg["p"], 16), int(cfg["r"], 16)
    official, powers = organizer(512, seed, prime, root)
    require((official, sha(record_raw), sha(raw)) == GOLDEN_INPUTS[f"512-{seed}"], "Source digest mismatch")
    require(len(rows) == 112 and all(len(row) == 512 for row in rows), "Wrong frame")
    require((record["n"], record["seed"], record["head"]) == (512, seed, 48), "Wrong record")
    require(record["official"] == official and record["frame"] == sha(raw), "Wrong source binding")
    incumbent = record["results"][0]
    word, coeff, cap = incumbent["word"], incumbent["coeff"], incumbent["q"]
    require(len(coeff) == 112 and sum(x*x for x in word) == cap > 0, "Wrong record grade")
    require(word == [sum(a*b for a, b in zip(coeff, col)) for col in zip(*rows)], "Record combination failed")
    for vector in [*rows, word]:
        hnf_membership(vector, prime, powers)
    head_change = fmpz_mat(json.loads(fetch("unimodular.json")))
    require(head_change.nrows() == head_change.ncols() == 48 and abs(head_change.det()) == 1,
            "Head change is not unimodular")
    return rows, word, cap, prime, powers, head_change, official


def schur_numerator(frame):
    work = integer_rows(frame * frame.transpose())
    previous = 1
    for j in range(48):
        pivot = work[j][j]
        require(pivot > 0, "Head Gram is not positive")
        for i in range(j + 1, 112):
            for k in range(j + 1, i + 1):
                value, rem = divmod(work[i][k]*pivot - work[i][j]*work[k][j], previous)
                require(rem == 0, "Nonintegral fraction-free elimination")
                work[i][k] = value
        previous = pivot
    return fmpz_mat([[work[max(i,j)+48][min(i,j)+48] for j in range(64)] for i in range(64)]), previous


def pair_labels(gram, denominator, cap, board):
    labels = {}
    zero_mixed = 0
    for i in range(64):
        for j in range(i+1, 64):
            a, b, c = int(gram[i,i]), int(gram[i,j]), int(gram[j,j])
            delta = a*c - b*b
            require(a > 0 and c > 0 and delta > 0, "Nonpositive pair form")
            board_mixed = False
            # Exactly one representative of each global sign pair; both relative signs remain.
            for x in range(isqrt(cap*denominator*c // delta) + 1):
                radius = isqrt(cap*denominator*c - delta*x*x)
                low, high = -((radius+b*x)//c), (radius-b*x)//c
                for y in range(max(low, 1) if x == 0 else low, high+1):
                    key = tuple((index,value) for index,value in ((i,x),(j,y)) if value)
                    cost = a*x*x + 2*b*x*y + c*y*y
                    require(0 < cost <= cap*denominator, "Ellipse endpoint error")
                    require(key not in labels or labels[key] == cost, "Inconsistent shared axis")
                    labels[key] = cost
                    board_mixed |= bool(x and y and cost <= board*denominator)
            zero_mixed += not board_mixed
    ordered = [()] + sorted(labels, key=lambda key: (labels[key],key))
    return labels, ordered, zero_mixed


def replay(seed, archive, matrices, executable):
    start = clock()
    rows, word, cap, prime, powers, head_change, official = load_fixture(archive, seed)
    board = (274772303847, 274583112094)[seed]
    require(board**256 < 512**512 * prime < (board+1)**256, "Wrong organizer squared threshold")
    frame = fmpz_mat(rows)
    schur, denominator = schur_numerator(frame)
    head = integer_rows(head_change * fmpz_mat(rows[:48]))
    head[0], head[1] = head[1], head[0]  # Independently changed enumeration order.
    mod = 65537
    modular_frame = nmod_mat(rows, mod)
    gram_mod = modular_frame * modular_frame.transpose()
    require(gram_mod.rank() == 112, "Frame does not have its full rank modulo 65537")
    rotations = [word] + [[-v for v in word[-j:]] + word[:-j] for j in range(1,512)]
    modular_rotations = nmod_mat(rotations, mod)
    coefficients = modular_rotations * modular_frame.transpose() * gram_mod.inv()
    in_frame = [i for i,row in enumerate((modular_rotations-coefficients*modular_frame).tolist()) if not any(row)]
    require(in_frame == [0], "Unexpected record rotation in the modular frame")
    setup = clock()-start
    results = {}
    for mode in ("literal", "quotient_lll"):
        began = clock()
        arm = matrices["cases"][str(seed)]["arms"][mode]
        transform = fmpz_mat(arm["tail_transform"])
        require(transform.nrows() == transform.ncols() == 64 and abs(transform.det()) == 1,
                "Tail change is not unimodular")
        if mode == "literal":
            require(all(transform[i,j] == int(i==j) for i in range(64) for j in range(64)), "Wrong literal chart")
        projected = transform * schur * transform.transpose()
        labels, ordered, zero_mixed = pair_labels(projected, denominator, cap, board)
        old_tail = nmod_mat([[int(coefficients[0,48+j]) for j in range(64)]], mod) * nmod_mat(arm["tail_transform"],mod).inv()
        old_support = sum(bool(x) for x in old_tail.entries())
        require(old_support > 2, "A record translate enters this two-coordinate union")
        tail = integer_rows(transform * fmpz_mat(rows[48:]))
        physical = head + tail
        full = fmpz_mat(physical)
        packed_t = arm["triangular_lower"]
        require(len(packed_t) == 112 and all(len(row) == i+1 for i,row in enumerate(packed_t)), "Wrong lower shape")
        require(all(abs(x) < 2**40 for row in packed_t for x in row) and all(packed_t[i][i] > 0 for i in range(112)), "Kernel matrix guard")
        lower = fmpz_mat([row + [0]*(111-i) for i,row in enumerate(packed_t)])
        remainder = SCALE*SCALE*(full*full.transpose()) - lower*lower.transpose()
        # Symmetry makes every eigenvalue real. Positive coefficients of det(xI+R)
        # rule out a root on [0,infinity), so R is positive definite.
        require(all(((-1)**(112-j))*value > 0 for j,value in enumerate(remainder.charpoly())),
                "Uncertified Loewner lower form")
        require(0 < cap*SCALE*SCALE < 2**62 and len(ordered) < 100000, "Kernel cap/count guard")
        require(all(abs(v) < 65536 for key in ordered for _,v in key), "Kernel amplitude guard")
        values = [cap*SCALE*SCALE,len(ordered),*(x for row in packed_t for x in row)]
        for key in ordered:
            values.extend([len(key),*(x for term in key for x in term)])
        packet = (" ".join(map(str,values)) + "\n").encode()
        prepared = clock()
        job = subprocess.run([str(executable)], input=packet, capture_output=True, check=True)
        native_cpu = clock()-prepared
        completed = nodes = leaf_count = current_leaves = 0
        leaves = []
        for line in job.stdout.splitlines():
            fields = line.split()
            require(bool(fields), "Empty kernel output")
            if fields[0] == b"done":
                require(len(fields) == 4, "Wrong completion record")
                label, count, nleaf = map(int, fields[1:])
                require(label == completed and nleaf == current_leaves and count >= 0, "Incomplete kernel label")
                completed += 1
                nodes += count
                leaf_count += nleaf
                current_leaves = 0
            else:
                require(fields[0] == b"leaf", "Unknown kernel record")
                label,*z = map(int,fields[1:])
                require(label == completed and len(z) == 48, "Wrong leaf coordinates")
                key = ordered[label]
                candidate = [sum(a*v for a,v in zip(z,col[:48])) + sum(v*col[48+i] for i,v in key)
                             for col in zip(*physical)]
                grade = sum(x*x for x in candidate)
                hnf_membership(candidate, prime, powers)
                require(label == 0 and not any(z) and grade == 0, "A nonzero outer leaf survived")
                leaves.append([label,grade])
                current_leaves += 1
        require(completed == len(ordered) and current_leaves == 0 and leaves == [[0,0]], "Incomplete or nonzero closed ball")
        results[mode] = dict(nonzero_projected_labels=len(labels),closed_labels=completed,
            board_labels=sum(cost <= board*denominator for cost in labels.values()),
            pairs=2016,board_no_mixed_pairs=zero_mixed,record_tail_support=old_support,
            exact_lower_positive=True,nodes=nodes,outer_leaves=leaves,
            packet_sha256=sha(packet),
            formation_cpu=prepared-began,native_cpu=native_cpu,total_cpu=clock()-began)
    return dict(n=512,seed=seed,cap=cap,board=board,hnf=official,record=GOLDEN_INPUTS[f"512-{seed}"][1],frame=GOLDEN_INPUTS[f"512-{seed}"][2],
                rotations_in_modular_frame=in_frame,source_setup_cpu=setup,arms=results,
                total_cpu=clock()-start,verified=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seeds",nargs="*",type=int,help="Optional seed 0 or 1")
    parser.add_argument("--fixtures",type=Path,default=HERE/"fixtures.tar.gz")
    parser.add_argument("--compiler",default=os.environ.get("CXX", "clang++"))
    args = parser.parse_args()
    seeds = args.seeds or [0,1]
    require(all(seed in (0, 1) for seed in seeds), "Unknown fixture")
    matrix_blob = (HERE/"pair-grams.json.gz").read_bytes()
    require(sha(matrix_blob) == MATRIX_SHA and sha((HERE/"pair-head.cpp").read_bytes()) == KERNEL_SHA, "Package data/code digest mismatch")
    matrices = json.loads(gzip.decompress(matrix_blob))
    require(matrices["scale"] == SCALE, "Wrong scale")
    require(sha(args.fixtures.read_bytes()) == FIXTURE_SHA, "Wrong shared head48 archive")
    compiler = shutil.which(args.compiler)
    require(compiler is not None, "A C++17 compiler is required")
    with tempfile.TemporaryDirectory(prefix="head48-pairs-") as directory, tarfile.open(args.fixtures,"r:gz") as archive:
        executable = Path(directory)/"check"
        began = clock()
        subprocess.run([compiler,"-O2","-std=c++17",str(HERE/"pair-head.cpp"),"-o",str(executable)],check=True)
        print(json.dumps(dict(kind="compilation",compiler=compiler,cpu=clock()-began,kernel=KERNEL_SHA)),flush=True)
        for seed in seeds:
            print(json.dumps(replay(seed,archive,matrices,executable),sort_keys=True),flush=True)


if __name__ == "__main__":
    main()
