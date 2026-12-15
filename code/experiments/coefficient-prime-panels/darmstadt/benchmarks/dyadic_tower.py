"""Construct full bases up a dyadic subfield tower and verify the short words returned."""
import argparse
import gzip
import hashlib
import json
import os
import re
import resource
import signal
import subprocess
import sys
import time
from pathlib import Path

from flint import fmpz_mat

INPUTS = {
    16: "c1b428171dacd7306a2ae19e99d574fc89e30707ad439eab5032e7db2c3c03ea",
    256: "c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71",
    512: "3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf",
    1024: "f9d90473ab874961eb5c6c9160c055373044f018f6365485892df66bca380440",
}


def integers(line):
    return list(map(int,re.findall(rb"-?\d+",line)))


def read_input(path):
    raw = path.read_bytes()
    lines = raw.splitlines()
    n, conductor, seed = integers(lines[-2])
    digest = hashlib.sha256(raw).hexdigest()
    assert n in INPUTS and digest == INPUTS[n] and conductor == 2*n and seed == 0
    assert len(lines) == n+3 and integers(lines[-1]) == [1]+[0]*(n-1)+[1]
    prime = integers(lines[0])[0]
    root = -integers(lines[1])[0] % prime
    assert pow(root,n,prime) == prime-1
    powers = [pow(root,j,prime) for j in range(n)]
    for i,line in enumerate(lines[:n]):
        assert integers(line)==[prime if i==0 else -powers[i]%prime]+[int(j==i) for j in range(1,n)]
    return n, prime, root, digest


def centered(a, p):
    return (a+p//2)%p-p//2


def double_basis(child, prime, root, certificate=None):
    """Even positions carry the full child kernel; odd positions project onto Z^d."""
    d = child.nrows()
    e = fmpz_mat([[int(i==0)] for i in range(d)])
    if certificate is None:
        coefficients = child.transpose().solve(prime*e)
        assert all(v.q==1 for v in coefficients)
        column = list(map(int,coefficients))
    else:
        column = certificate
    assert child.transpose()*fmpz_mat(d,1,column)==prime*e
    big_powers = [pow(root,2*i+1,prime) for i in range(d)]
    # A pure even lift appends exactly d zero coefficients to the
    # representation of P e_0. Drop identically zero product terms.
    if certificate is None:
        numerators = fmpz_mat([[centered(-power*u,prime) for u in column]
                               for power in big_powers])*child
    else:
        active = [i for i,u in enumerate(column) if u]
        physical_rows = child.tolist()
        active_rows = fmpz_mat([physical_rows[i] for i in active])
        numerators = fmpz_mat([[centered(-power*column[i],prime) for i in active]
                               for power in big_powers])*active_rows
    lifts = []
    for i, row in enumerate(numerators.tolist()):
        vector = [int(v)//prime for v in row]
        assert all(a*prime==v for a,v in zip(vector,row))
        lifts.append([value for j,a in enumerate(vector) for value in (a,int(i==j))])
    even = [[value for a in row for value in (int(a),0)] for row in child.tolist()]
    return fmpz_mat(even+lifts)


def pack(matrix):
    return ("["+"\n".join("["+" ".join(map(str,row))+"]" for row in matrix.tolist())+"]\n").encode()


def propose(binary, data, seconds):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    proc = subprocess.Popen([str(binary.resolve())], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, start_new_session=True, env=env)
    try:
        out, err = proc.communicate(data, timeout=seconds)
        status = "returned" if proc.returncode==0 else "reducer-error"
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid,signal.SIGKILL)
        out, err = proc.communicate()
        status = "timeout"
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    report = dict(status=status, returncode=proc.returncode, limit_seconds=seconds,
                  process_wall_seconds=time.monotonic()-start,
                  process_cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime)
    if status != "returned":
        report["diagnostic"] = err.decode(errors="replace")[-300:]
        return None, report
    return fmpz_mat([integers(raw) for raw in re.findall(rb"\[([^\[\]]+)\]",out)]), report


def validate(matrix, rank, prime, root):
    assert matrix.nrows()==matrix.ncols()==rank
    powers=fmpz_mat(rank,1,[pow(root,j,prime) for j in range(rank)])
    assert all(v%prime==0 for v in matrix*powers)
    assert abs(matrix.det())==prime


def lightest(matrix):
    pairs=((sum(int(v)**2 for v in row),tuple(map(int,row))) for row in matrix.tolist())
    return min(pairs)


def lift_checkpoint(instance, checkpoint, output):
    n, prime, root, digest = read_input(instance)
    raw = gzip.decompress(checkpoint.read_bytes())
    child = fmpz_mat([integers(row) for row in re.findall(rb"\[([^\[\]]+)\]", raw)])
    d = initial_rank = child.nrows()
    if d < 1 or n % d or d & (d-1):
        raise ValueError("Child rank must be a dyadic divisor of the ambient rank")
    validate(child, d, prime, pow(root,n//d,prime))
    child_hash = hashlib.sha256(pack(child)).hexdigest()
    start = time.monotonic()
    levels = []
    if d < n:
        e = fmpz_mat(d,1,[prime]+[0]*(d-1))
        coordinates = child.transpose().solve(e)
        assert all(v.q==1 for v in coordinates)
        certificate = list(map(int,coordinates))
    while d < n:
        # The new matrix, with columns ordered even then odd, has top block
        # [child,0] and bottom block [lifts,I]. Its absolute determinant
        # stays P, and the even rows still give P e_0 with these coefficients.
        child = double_basis(child,prime,pow(root,n//(2*d),prime),certificate)
        certificate.extend([0]*d)
        d *= 2
        powers = fmpz_mat(d,1,[pow(root,i*(n//d),prime) for i in range(d)])
        assert all(v%prime==0 for v in child*powers)
        levels.append(dict(dimension=d,basis_sha256=hashlib.sha256(pack(child)).hexdigest()))
    full = pack(child)
    (output/"full-basis.fplll.gz").write_bytes(gzip.compress(full,mtime=0))
    record = dict(rank=n,official_sha256=digest,child_rank=initial_rank,
                  child_basis_sha256=child_hash,full_basis_sha256=hashlib.sha256(full).hexdigest(),
                  levels=levels,lift_wall_seconds=time.monotonic()-start)
    (output/"result.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record,indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("flatter",type=Path,nargs="?",help="reducer executable for timed tower runs")
    parser.add_argument("output",type=Path,help="fresh directory for authenticated checkpoints")
    parser.add_argument("--terminal-seconds",type=int,default=2400)
    parser.add_argument("--raw-terminal",action="store_true",help="also run the same reducer on the raw HNF for the same terminal allowance")
    parser.add_argument("--raw-only",action="store_true",help="time the direct full-HNF reducer alone")
    parser.add_argument("--lift-child",type=Path,help="reconstruct the full basis from a verified gzip child checkpoint without running a reducer")
    args=parser.parse_args()
    if not __debug__ or args.terminal_seconds<1:
        parser.error("enable assertions and supply a positive wall budget")
    sys.set_int_max_str_digits(0)
    if args.lift_child is not None and (args.flatter is not None or args.raw_only or args.raw_terminal):
        parser.error("--lift-child only accepts the instance and output directory")
    if args.lift_child is None and args.flatter is None:
        parser.error("supply a reducer executable or --lift-child")
    args.output.mkdir(exist_ok=False,parents=True)
    if args.lift_child is not None:
        lift_checkpoint(args.instance,args.lift_child,args.output)
        return
    start=time.monotonic()
    n, prime, root, digest=read_input(args.instance)
    child=fmpz_mat([[prime]])
    reducer_hash=hashlib.sha256(args.flatter.read_bytes()).hexdigest()
    record=dict(rank=n,official_sha256=digest,flatter_sha256=reducer_hash,levels=[])
    def save():
        temp=args.output/"result.tmp"
        temp.write_text(json.dumps(record,indent=2)+"\n")
        temp.replace(args.output/"result.json")
    levels = range(1,n.bit_length()) if not args.raw_only else ()
    for j in levels:
        m=2**j
        child_root=pow(root,n//m,prime)
        setup=time.monotonic()
        original=double_basis(child,prime,child_root)
        pre=lightest(original)
        data=pack(original)
        level=dict(dimension=m,max_input_bits=max(abs(int(v)).bit_length() for v in original),
                   input_best_squared=str(pre[0]),basis_sha256=hashlib.sha256(data).hexdigest(),
                   construction_wall_seconds=time.monotonic()-setup)
        if m<=16:
            start_lll=time.monotonic()
            candidate=original.lll()
            level["reduction"]=dict(engine="FLINT LLL",status="returned",wall_seconds=time.monotonic()-start_lll)
        else:
            limits={32:90,64:150,128:240,256:300,512:420}
            seconds=args.terminal_seconds if m==n else limits[m]
            candidate,level["reduction"]=propose(args.flatter,data,seconds)
        if candidate is not None:
            validate(candidate,m,prime,child_root)
            child=candidate
            best=min(pre,lightest(candidate))
        else:
            # Block triangular construction preserves determinant P, even on a timeout.
            child=original
            best=pre
        word=[0]*n
        word[::n//m]=best[1]
        assert sum(v*v for v in word)==best[0]>0
        assert sum(v*pow(root,i,prime) for i,v in enumerate(word))%prime==0
        level.update(squared_norm=str(best[0]),word_sha256=hashlib.sha256(json.dumps(word,separators=(",",":")).encode()).hexdigest())
        record["levels"].append(level)
        if "best_squared" not in record or best[0]<int(record["best_squared"]):
            record.update(best_squared=str(best[0]),best_word=word,best_level=m)
        record["total_wall_seconds"]=time.monotonic()-start
        save()
        print(m,level['reduction']['status'],best[0].bit_length(),"bits",flush=True)
        if m==n:
            (args.output/"full-basis.fplll.gz").write_bytes(gzip.compress(pack(child),mtime=0))
    if args.raw_terminal or args.raw_only:
        lines=args.instance.read_bytes().splitlines()
        raw=fmpz_mat([integers(row) for row in lines[:n]])
        candidate,report=propose(args.flatter,pack(raw),args.terminal_seconds)
        if candidate is not None:
            validate(candidate,n,prime,root)
            q,w=lightest(candidate)
            report.update(best_squared=str(q),word=w)
        record["raw_hnf_comparison"]=report
        save()


if __name__=="__main__":
    main()
