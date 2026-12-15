"""Reconstruct a final coordinate-section input using the determinant of its identity border."""
import argparse
import gzip
import json
import re
import time
from pathlib import Path

from flint import fmpz_mat, fmpz_mod_ctx, fmpz_mod_mat

from block_sections import checked_input
from section_search import WIDTHS, digest, extend, grade, reduce, save, serialize, supplier, validate_rows


def read_basis(path):
    data=gzip.decompress(path.read_bytes())
    return [[int(v) for v in re.findall(rb"-?\d+",r)] for r in re.findall(rb"\[([^\[\]]+)\]",data)]


def compiled_extend(rows, source, width, p, powers):
    matrix, u = source
    old, m = len(rows), len(u)
    ctx = fmpz_mod_ctx(p)
    multipliers = fmpz_mod_mat(width-old, 1, [-x for x in powers[old:width]], ctx)
    residues = (multipliers * fmpz_mod_mat([u], ctx)).tolist()
    half = p//2
    centered = []
    for row in residues:
        values = list(map(int,row))
        centered.append([v-p if v>half else v for v in values])
    # FLINT rejects a nonintegral matrix quotient, and uses GMP for the wide divisions.
    corrections = ((fmpz_mat(centered)*matrix)/p).tolist()
    result = [row+[0]*(width-old) for row in rows]
    for j, row in enumerate(corrections,old):
        result.append(list(map(int,row))+[int(i==j) for i in range(m,width)])
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rank",type=int,required=True,choices=WIDTHS)
    ap.add_argument("--input-dir",type=Path)
    ap.add_argument("--previous-basis",type=Path,required=True)
    ap.add_argument("--correcting-basis",type=Path,required=True)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--compiled-arithmetic",action="store_true",help="use FLINT modular multiplication and exact matrix division")
    ap.add_argument("--flatter",type=Path,help="optionally reduce the verified final input")
    ap.add_argument("--seconds",type=float,help="elapsed allowance for the optional reducer")
    args=ap.parse_args()
    if not __debug__:raise RuntimeError("Enable assertions")
    out=args.output_dir
    out.mkdir(parents=True,exist_ok=True)
    n=args.rank; width=WIDTHS[n][-1]
    cold=time.monotonic();cpu=time.process_time()
    p,powers,cap,_,h=checked_input(n,args.input_dir)
    rows=read_basis(args.previous_basis); corr=read_basis(args.correcting_basis)
    old=len(rows)
    assert len(corr)<=old<width and width<n
    validate_rows(rows,p,powers,old)
    validate_rows(corr,p,powers,len(corr))
    source=supplier(corr,p)
    start=time.monotonic();start_cpu=time.process_time()
    make = compiled_extend if args.compiled_arithmetic else extend
    full=make(rows,source,width,p,powers)
    assert len(full)==width and all(len(row)==width for row in full)
    # Exact equality of the old top block and the identity border proves det=±P.
    assert all(row[:old]==base and not any(row[old:]) for base,row in zip(rows,full))
    for j,row in enumerate(full[old:],old):
        assert len(row)==width and row[old:]==[int(i==j) for i in range(old,width)]
        assert sum(x*a for x,a in zip(row,powers))%p==0
    certificate=min(full,key=grade)
    assert grade(certificate)>0
    raw=serialize(full)
    inp=out/"input.txt";inp.write_bytes(raw)
    rec=dict(rank=n,previous_rank=old,correcting_rank=len(corr),final_rank=width,official_hnf_sha256=h,
        arithmetic=("FLINT modular matrix" if args.compiled_arithmetic else "Python modular products"),
        source_sha256=digest(Path(__file__).read_bytes()), input_basis_sha256=digest(raw),
        original_squared_grade=grade(certificate), best_word=certificate,
        preparation_seconds=time.monotonic()-start, preparation_cpu_seconds=time.process_time()-start_cpu,
        cold_reconstruction_seconds=time.monotonic()-cold,cold_reconstruction_cpu_seconds=time.process_time()-cpu,
        certified_abs_determinant="P",route="Earlier basis and correcting prefix are individually verified; the final determinant follows from the lower block triangular form.")
    save(out/"setup.json",rec)
    if not args.flatter:
        print(json.dumps({k:v for k,v in rec.items() if k!="best_word"}),flush=True)
        return
    if not args.seconds or args.seconds<=0:raise ValueError("Positive elapsed limit required")
    path,stats=reduce(args.flatter.resolve(),inp,out,args.seconds)
    if stats["status"]=="complete":
        raw=path.read_bytes()
        reduced=[[int(v) for v in re.findall(rb"-?\d+",r)] for r in re.findall(rb"\[([^\[\]]+)\]",raw)]
        b=validate_rows(reduced,p,powers,width)
        stats.update(output_basis_sha256=digest(raw),verified_minimum_row_grade=grade(b))
        if grade(b)<grade(certificate):certificate=b
        (out/f"basis-{width}.gz").write_bytes(gzip.compress(raw,mtime=0))
    stats.update(rank=n, final_rank=width, allowance_seconds=args.seconds,input_basis_sha256=rec["input_basis_sha256"],
        executable_sha256=digest(args.flatter.read_bytes()), best_word=certificate,
        best_verified_squared_grade=grade(certificate), qualifies=grade(certificate)<=cap)
    save(out/"result.json",stats)
    print(json.dumps({k:v for k,v in stats.items() if k!="best_word"}),flush=True)


if __name__=="__main__":
    main()
