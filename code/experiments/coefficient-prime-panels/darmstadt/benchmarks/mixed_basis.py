"""Construct and reduce an original ideal basis from a packet generator and a few rotations of a second word."""
import argparse
import gzip
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

from flint import fmpz_mat, fmpz_mod_ctx, fmpz_mod_mat, fmpz_poly

from dyadic_tower import integers, pack, read_input
from mixed_packets import adjugate, modulus
from section_search import reduce, save


def fingerprint(raw):
    return hashlib.sha256(raw).hexdigest()


def rotate(row):
    return [-row[-1], *row[:-1]]


def lightest(rows):
    return min(rows, key=lambda v: sum(x*x for x in v))


def construct(w, v, prime):
    n = len(w)
    step = math.gcd(n, *(i for i, x in enumerate(w) if x))
    degree = n // step
    g = fmpz_poly(w[::step])
    phi = modulus(degree)
    adj, denominator = adjugate(g, degree)
    assert denominator > 0 and denominator**step % prime == 0

    # In first-generator coordinates the second word is u/D modulo Z^n.
    u = [0]*n
    for lane in range(step):
        part = fmpz_poly(v[lane::step])
        numerator = (part*adj) % phi
        assert (g*numerator) % phi == denominator*part
        u[lane::step] = [int(numerator[i]) % denominator for i in range(degree)]
    rotations = [u]
    for _ in range(1, step):
        rotations.append(rotate(rotations[-1]))

    diagonal = [[denominator*int(i==j) for j in range(step)] for i in range(step)]
    projected = fmpz_mat(diagonal + [row[:step] for row in rotations])
    echelon, change = projected.hnf(transform=True)
    # Every lifted head needs an integer expression in the supplied rotations.
    # Membership and det(heads)=P below certify the full physical index.
    assert change*projected == echelon
    top = echelon.tolist()
    assert not any(any(row) for row in top[step:])
    heads = fmpz_mat(top[:step])
    assert abs(heads.det()) == prime
    # The identity rows only contribute to these first step coordinates.
    multipliers = [list(row[step:]) for row in change.tolist()[:step]]
    ctx = fmpz_mod_ctx(denominator)
    tails = (fmpz_mod_mat(multipliers, ctx) *
             fmpz_mod_mat([row[step:] for row in rotations], ctx)).tolist()

    lifted = []
    for head, tail in zip(heads.tolist(), tails):
        numerator = list(map(int,head))
        for entry in tail:
            x = int(entry)
            numerator.append(x if 2*x <= denominator else x-denominator)
        word = [0]*n
        for lane in range(step):
            product = (fmpz_poly(numerator[lane::step])*g) % phi
            assert all(x % denominator == 0 for x in product)
            word[lane::step] = [int(product[i])//denominator for i in range(degree)]
        lifted.append(word)

    # Multiplication by w has absolute determinant D^step. Our coordinate
    # basis is [heads/D, tails/D; 0, I], so its physical determinant is P.
    current = list(w)
    rows = list(lifted)
    for j in range(n):
        if j >= step:
            rows.append(current)
        current = rotate(current)
    assert len(rows) == n and all(len(row)==n for row in rows)
    return rows, dict(child_degree=degree,rotations_of_second_word=step,
        retained_rotations_of_first_word=n-step,denominator_bits=denominator.bit_length(),
        projected_head_determinant_is_official_index=True,
        fewer_rotations_have_insufficient_order=denominator**(step-1)<denominator**step//prime)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("generators",type=Path,help="mixed_packets.py receipt")
    parser.add_argument("output",type=Path,help="fresh output directory")
    parser.add_argument("--flatter",type=Path,help="optional flatter executable for a timed reduction")
    parser.add_argument("--seconds",type=int,default=720,help="reducer wall time, excluding construction and checking")
    args=parser.parse_args()
    if not __debug__ or args.seconds < 1:
        parser.error("Enable assertions and provide a positive time limit")
    sys.set_int_max_str_digits(0)
    args.output.mkdir(parents=True,exist_ok=False)
    start=time.monotonic(); cpu=time.process_time()
    n,prime,root,official=read_input(args.instance)
    raw=args.generators.read_bytes(); data=json.loads(raw)
    assert data["rank"]==n and data["official_sha256"]==official
    w=data["tower_generator"]; v=data["second_generator_reduced"]
    assert len(w)==len(v)==n and any(w) and any(v)
    powers=fmpz_mat(n,1,[pow(root,i,prime) for i in range(n)])
    assert all(x % prime==0 for x in fmpz_mat([w,v])*powers)
    rows,details=construct(w,v,prime)
    matrix=fmpz_mat(rows)
    assert all(x % prime==0 for x in matrix*powers)
    initial=lightest(rows)
    grade=sum(x*x for x in initial)
    encoded=pack(matrix)
    inp=args.output/"input.fplll"; inp.write_bytes(encoded)
    cap=data["individually_excluded_through"]
    assert cap**(n//2) < n**n*prime < (cap+1)**(n//2)
    info=dict(rank=n,official_hnf_sha256=official,generators_sha256=fingerprint(raw),
        source_sha256=fingerprint(Path(__file__).read_bytes()),input_basis_sha256=fingerprint(encoded),
        input_bytes=len(encoded),input_max_coefficient_bits=max(abs(x).bit_length() for row in rows for x in row),
        board_cap=cap,verified_full_ideal=True,initial_best_squared_grade=grade,initial_best_word=initial,
        setup_wall_seconds=time.monotonic()-start,setup_cpu_seconds=time.process_time()-cpu,**details)
    save(args.output/"setup.json",info)
    print(n,"original input certified",info["setup_wall_seconds"],grade,flush=True)
    if not args.flatter:
        return
    info["reducer_sha256"]=fingerprint(args.flatter.read_bytes())
    info["elapsed_reducer_allowance_seconds"]=args.seconds
    result,stats=reduce(args.flatter.resolve(),inp,args.output,args.seconds)
    info.update(stats)
    best=initial
    if stats["status"]=="complete":
        raw=result.read_bytes()
        reduced=fmpz_mat([integers(row) for row in re.findall(rb"\[([^\[\]]+)\]",raw)])
        assert reduced.nrows()==reduced.ncols()==n
        assert all(x % prime==0 for x in reduced*powers) and abs(reduced.det())==prime
        values=[list(map(int,row)) for row in reduced.tolist()]
        candidate=lightest(values)
        q=sum(x*x for x in candidate)
        if q<grade:
            best=candidate
        info.update(returned_basis_sha256=fingerprint(raw),returned_best_squared_grade=q,
                    returned_determinant_and_every_original_word_verified=True)
        (args.output/"returned.fplll.gz").write_bytes(gzip.compress(raw,mtime=0))
    score=sum(x*x for x in best)
    info.update(best_verified_original_word=best,best_verified_original_squared_grade=score,
                qualifies=0<score<=cap,total_wall_seconds=time.monotonic()-start)
    save(args.output/"result.json",info)
    print(n,stats["status"],score,info["total_wall_seconds"],flush=True)

if __name__=="__main__":
    main()
