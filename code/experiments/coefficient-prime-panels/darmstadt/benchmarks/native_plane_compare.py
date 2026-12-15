"""Measure numerical fplll on the full saturated Ep+EX^j section at the attained cap."""
import argparse
import gzip
import json
import math
import re
import resource
import subprocess
import tempfile
import time
from pathlib import Path

from flint import arb_mat, ctx, fmpz_mat, fmpz_poly
from dyadic_tower import integers, pack, validate
from mixed_packets import field_norm
from native_line_shell import AUTH, rotate, sha

HERE = Path(__file__).resolve().parent


def zero_last_slice(rows, q):
    # A nonzero integer last coefficient costs at least the last squared
    # Gram--Schmidt length, the quotient of the two leading Gram determinants.
    matrix = fmpz_mat(rows)
    gram = matrix*matrix.transpose()
    prefix = fmpz_mat([row[:-1] for row in gram.tolist()[:-1]])
    for bits in (128, 512, 2048):
        with ctx.workprec(bits):
            den = arb_mat(prefix).det()
            if not den > 0:
                continue
            ratio = arb_mat(gram).det()/den/q
            if ratio > 1:
                exponent = 0
                while ratio > 2**(exponent+1):
                    exponent += 1
                return dict(last_gs_squared_strictly_exceeds_cap_times_power_two=exponent,
                            arb_precision_bits=bits,necessary_last_coefficients=[0],
                            gram_rank=matrix.nrows(),remaining_rank=matrix.nrows()-1)
    raise ArithmeticError("could not certify that all other last-coefficient fibers miss")


def run(instance, kernel, seconds, slice_last=False):
    begin = time.monotonic()
    cpu = time.process_time()
    initial = resource.getrusage(resource.RUSAGE_CHILDREN)
    raw = instance.read_bytes()
    lines = raw.splitlines()
    n, conductor, seed = integers(lines[-2])
    d = 128
    s = n // d
    j = {512: 0, 1024: 2}[n]
    assert conductor == 2*n and seed == 0 and sha(raw) == AUTH[n]
    assert len(lines) == n+3
    modulus = integers(lines[0])[0]
    alpha = -integers(lines[1])[0] % modulus
    assert pow(alpha, n, modulus) == modulus-1
    powers = [1]
    for _ in range(1, n):
        powers.append(powers[-1]*alpha % modulus)
    word_data = (HERE / f"native-word-{n}.json").read_bytes()
    record = json.loads(word_data)
    p = record["best_word"]
    assert len(p) == n and record["input_sha256"] == AUTH[n]
    q = sum(x*x for x in p)
    assert q == record["best_squared"] and sum(a*b for a,b in zip(p,powers)) % modulus == 0
    # Tail content one forces the multiplier of p integral. The remaining coefficient
    # at j lies in the child congruence kernel, since alpha is a unit.
    norms = [field_norm(fmpz_poly(p[i::s]),d) for i in range(s) if i != j and any(p[i::s])]
    assert math.gcd(*norms) == 1
    child_file = HERE / f"tower-{n}-child128.fplll.gz"
    child_raw = gzip.decompress(child_file.read_bytes())
    child = fmpz_mat([integers(row) for row in re.findall(rb"\[([^\[\]]+)\]", child_raw)])
    validate(child,d,modulus,pow(alpha,s,modulus))
    shifts = [rotate(p,i*s) for i in range(d)]
    expected = set(shifts) | {tuple(-x for x in row) for row in shifts}
    rows = list(shifts)
    for row in child.tolist():
        w = [0]*n
        w[j::s] = map(int,row)
        rows.append(w)
    assert all(sum(a*b for a,b in zip(w,powers)) % modulus == 0 for w in rows)
    full_basis = pack(fmpz_mat(rows))
    slice_proof = zero_last_slice(rows, q) if slice_last else None
    basis_data = pack(fmpz_mat(rows[:-1])) if slice_last else full_basis
    setup = time.monotonic()-begin
    print(f"rank {n} full rank-256 plane basis verified in {setup:.3f} s", flush=True)

    # Identity control has exactly two unsigned coordinate axes through squared cap one.
    ctrl = subprocess.run([str(kernel),"1"],input=b"[[1 0]\n[0 1]]\n",capture_output=True,
                          check=True,timeout=10)
    assert json.loads(ctrl.stdout)["signed_count"] == 4
    start = time.monotonic()
    with tempfile.TemporaryFile() as errors:
        proc = subprocess.Popen([str(kernel),str(q)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=errors)
        try:
            stdout = proc.communicate(input=basis_data,timeout=seconds)[0]
            status = "returned" if proc.returncode == 0 else "error"
        except subprocess.TimeoutExpired:
            proc.kill()
            stdout = proc.communicate()[0]
            status = "timeout"
        elapsed = time.monotonic()-start
        errors.seek(0)
        raw_log = errors.read()
        discarded_bytes = 0
        if status == "timeout" and raw_log and not raw_log.endswith(b"\n"):
            boundary = raw_log.rfind(b"\n") + 1
            discarded_bytes = len(raw_log)-boundary
            raw_log = raw_log[:boundary]
        log = raw_log.decode().splitlines()
    seen = set()
    last = None
    first = None
    unexpected = []
    started = False
    for line in log:
        if not line.startswith("{"):
            unexpected.append(line)
            continue
        event = json.loads(line)
        if event["event"] == "enumeration_start":
            started = True
        elif event["event"] == "pair":
            w = tuple(event["vector"])
            assert len(w) == n and w not in seen
            assert sum(a*a for a in w) == event["squared_norm"] <= q
            assert sum(a*b for a,b in zip(w,powers)) % modulus == 0
            assert w in expected
            seen.add(w)
            seen.add(tuple(-a for a in w))
            assert event["signed_count"] == len(seen)
            last = event["elapsed_ms"]
            if first is None:
                first = last
    summary = json.loads(stdout) if status=="returned" else None
    if summary:
        assert summary["signed_count"] == len(seen)
    cpu_end = resource.getrusage(resource.RUSAGE_CHILDREN)
    return dict(ambient_rank=n,section_rank=2*d,coordinate_packet=j,original_sha256=AUTH[n],
                source_word_sha256=sha(word_data),child_basis_uncompressed_sha256=sha(child_raw),
                plane_basis_sha256=sha(full_basis),enumerated_basis_sha256=sha(basis_data),
                last_coefficient_certificate=slice_proof,basis_order="all signed child shifts of the supplied word (one row per antipodal pair), then all rows of the supplied reduced child basis in packet j",
                gcd_of_nonzero_tail_norms=math.gcd(*norms),full_child_determinant_is_official_index=True,
                supplied_closed_squared_cap=q,known_signed_shell=len(expected),rank_two_control_count=4,
                limit_seconds=seconds,numerical_status=status,returncode=proc.returncode,
                enumeration_started=started,signed_words_individually_repriced=len(seen),first_pair_ms=first,
                last_pair_ms=last,recovered_expected_shell=seen==expected,
                signed_set_sha256=sha(json.dumps(sorted(seen),separators=(",",":")).encode()),
                warnings=unexpected,trailing_bytes_discarded_on_timeout=discarded_bytes,numerical_summary=summary,basis_setup_wall_seconds=setup,
                numerical_solver_wall_seconds=elapsed,total_wall_seconds=time.monotonic()-begin,
                controller_cpu_seconds=time.process_time()-cpu,
                children_cpu_seconds=cpu_end.ru_utime+cpu_end.ru_stime-initial.ru_utime-initial.ru_stime,
                solver_sha256=sha(kernel.read_bytes()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("kernel",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--seconds",type=int,default=300)
    parser.add_argument("--slice-last",action="store_true",help="certify that all nonzero last-coordinate fibers miss before calling rank-255 fplll")
    args = parser.parse_args()
    result = run(args.instance,args.kernel.resolve(),args.seconds,args.slice_last)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(result["ambient_rank"],result["numerical_status"],result["signed_words_individually_repriced"],result["total_wall_seconds"],flush=True)
