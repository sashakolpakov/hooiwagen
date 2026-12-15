"""Search a dyadic ideal in an augmented basis with short radix digits."""
import argparse
import gzip
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

from flint import fmpz_mat
from dyadic_tower import pack, propose, read_input, validate


def digits(value, bits, count):
    mask = (1 << bits) - 1
    return [(value >> (j * bits)) & mask for j in range(count)]


def radix_basis(n, modulus, root, bits, scale):
    base = 1 << bits
    count = (modulus.bit_length() + bits - 1) // bits
    rows = []
    for j in range(count - 1):
        row = [0] * (n + count)
        row[n+j], row[n+j+1] = base*scale, -scale
        rows.append(row)
    rows.append([0]*n + [s*scale for s in digits(modulus,bits,count)])
    power = 1
    for j in range(n):
        row = [0]*n + [s*scale for s in digits(power,bits,count)]
        row[j] = 1
        rows.append(row)
        power = power*root % modulus
    return fmpz_mat(rows), count


def inspect(matrix, n, modulus, root, bits, scale):
    powers = [pow(root,j,modulus) for j in range(n)]
    radix = [pow(2,j*bits,modulus) for j in range(matrix.ncols()-n)]
    kernel_rows = 0
    passing = []
    for row in matrix.tolist():
        z = list(map(int,row[:n]))
        tail = list(map(int,row[n:]))
        assert all(a%scale==0 for a in tail)
        lhs = sum(a*b for a,b in zip(z,powers)) % modulus
        rhs = sum((a//scale)*b for a,b in zip(tail,radix)) % modulus
        if lhs != rhs:
            raise ValueError("Reduced row violates the original evaluation congruence")
        if not any(tail):
            kernel_rows += 1
        if lhs == 0 and any(z):
            passing.append((sum(a*a for a in z),z))
    if not passing:
        return dict(zero_tail_rows=kernel_rows,original_candidates=0)
    grade, word = min(passing)
    return dict(zero_tail_rows=kernel_rows,original_candidates=len(passing),
                best_squared=str(grade),best_word=word)


def recover_kernel(matrix, n, scale):
    """Eliminate the digit coordinates over the integers, retaining all original words."""
    direct, residual = [], []
    for row in matrix.tolist():
        if any(row[n:]):
            residual.append(row)
        else:
            direct.append(row[:n])
    if len(direct) < n:
        physical = fmpz_mat([row[:n] for row in residual])
        tails = fmpz_mat([[a//scale for a in row[n:]] for row in residual])
        echelon, transform = tails.hnf(transform=True)
        assert transform*tails == echelon
        zero_rows = [i for i,row in enumerate(echelon.tolist()) if not any(row)]
        transform_rows = transform.tolist()
        relations = fmpz_mat([transform_rows[i] for i in zero_rows])
        direct.extend((relations*physical).tolist())
    if len(direct) != n:
        raise ValueError("The integer carry kernel has the wrong rank")
    return fmpz_mat(direct)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("flatter",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--bits",type=int,default=128)
    parser.add_argument("--cap",type=int,required=True)
    parser.add_argument("--seconds",type=int,default=1800)
    parser.add_argument("--control-counter",type=Path,help="compare the complete rank-16 ball with the archived signed vectors")
    parser.add_argument("--kernel-basis",type=Path,help="eliminate the carry coordinates and save a verified full original basis")
    args = parser.parse_args()
    if not __debug__ or min(args.cap,args.bits,args.seconds)<=0 or args.output.exists():
        parser.error("Enable assertions, use positive parameters and a fresh output file")
    sys.set_int_max_str_digits(0)
    start = time.monotonic()
    n, modulus, root, digest = read_input(args.instance)
    if args.control_counter and (n!=16 or args.cap!=1711513):
        parser.error("The complete-vector control uses rank 16 at squared cap 1711513")
    if args.kernel_basis and args.kernel_basis.exists():
        parser.error("Choose a fresh kernel basis path")
    scale = math.isqrt(args.cap)+1
    matrix, count = radix_basis(n,modulus,root,args.bits,scale)
    data = pack(matrix)
    # Carry rows identify e_j with (2^bits)^j e_0; the modulus digit row
    # imposes modulus*e_0=0. The unscaled syndrome kernel has index modulus.
    assert scale*scale>args.cap and matrix.nrows()==matrix.ncols()==n+count
    record = dict(rank=n,input_sha256=digest,cap=args.cap,scale=scale,
                  digit_bits=args.bits,carry_dimensions=count,dimension=n+count,
                  original_entry_bits=modulus.bit_length(),
                  maximum_entry_bits=max(abs(v).bit_length() for v in matrix),
                  constructed_basis_sha256=hashlib.sha256(data).hexdigest(),
                  reducer_sha256=hashlib.sha256(args.flatter.read_bytes()).hexdigest(),
                  setup_seconds=time.monotonic()-start)
    args.output.write_text(json.dumps(record,indent=2)+"\n")
    reduced, report = propose(args.flatter,data,args.seconds)
    record["reduction"] = report
    if reduced is not None:
        if reduced.nrows()!=n+count or reduced.ncols()!=n+count:
            raise ValueError("Unexpected reducer output dimensions")
        record["checked_rows"] = inspect(reduced,n,modulus,root,args.bits,scale)
        if args.kernel_basis:
            kernel_start = time.monotonic()
            kernel = recover_kernel(reduced,n,scale)
            validate(kernel,n,modulus,root)
            basis_bytes = pack(kernel)
            args.kernel_basis.write_bytes(gzip.compress(basis_bytes,mtime=0))
            record["full_kernel_basis_sha256"] = hashlib.sha256(basis_bytes).hexdigest()
            record["kernel_recovery_seconds"] = time.monotonic()-kernel_start
            record["max_kernel_entry_bits"] = max(abs(v).bit_length() for v in kernel)
            grade,word = min((sum(int(a)**2 for a in row),list(map(int,row)))
                             for row in kernel.tolist())
            record["kernel_best_squared"] = str(grade)
            record["kernel_best_word"] = word
        if args.control_counter:
            run = subprocess.run([str(args.control_counter.resolve()), str(args.cap)],
                                 input=pack(reduced), capture_output=True, check=True, timeout=120)
            control = json.loads(run.stdout)
            expected_path = Path(__file__).resolve().parents[1]/"shortest-vectors.json.gz"
            expected = json.loads(gzip.decompress(expected_path.read_bytes()))["instances"]["darmstadt-rank16-seed0"]
            assert all(not any(row[n:]) for row in control["vectors"])
            projected = sorted(row[:n] for row in control["vectors"])
            assert projected == expected["vectors"]
            record["complete_control"] = dict(signed_count=len(projected),nodes=control["nodes"],
                                              original_shell_sha256=expected["shell_sha256"])
    record["total_wall_seconds"] = time.monotonic()-start
    args.output.write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps({k:v for k,v in record.items() if k!="checked_rows"}))


if __name__ == "__main__":
    main()
