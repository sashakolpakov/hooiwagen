"""Progressively reduce consecutive coordinate sections of the two official dyadic ideals."""
import argparse
import gzip
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

from flint import fmpz_mat
from block_sections import checked_input

WIDTHS = {512:[8,16,32,64,112,176,240,312], 1024:[8,16,32,64,112,176,256,384,480,604]}
LIMITS = [32,45,60,80,110,150,180,180,180]
digest = lambda b: hashlib.sha256(b).hexdigest()


def grade(row):
    return sum(v*v for v in row)


def save(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2)+"\n")
    tmp.replace(path)


def serialize(rows):
    return ("["+"\n".join("["+" ".join(map(str,row))+"]" for row in rows)+"]\n").encode()


def supplier(rows, p):
    # P e_0 has an integral coordinate vector u in a full basis A of the prefix.
    # For each new exponent j, centering -a^j u mod P produces a compact numerator
    # r with rA/P integral and of evaluation -a^j mod P. Appending e_j then
    # preserves the required congruence and the triangular extension determinant.
    size = len(rows)
    matrix = fmpz_mat(rows)
    rhs = fmpz_mat(size,1,[p]+[0]*(size-1))
    solved = matrix.transpose().solve(rhs)
    assert all(int(v.denominator)==1 for v in solved)
    u = [int(v.numerator) for v in solved]
    assert fmpz_mat([u])*matrix == rhs.transpose()
    return matrix,u


def extend(rows, source, width, p, powers):
    matrix,u = source
    old = len(rows)
    assert old < width and matrix.nrows() <= old
    size = matrix.nrows()
    coeff = [[(-powers[j]*v+p//2)%p-p//2 for v in u] for j in range(old,width)]
    products = fmpz_mat(coeff)*matrix
    assert all(v%p==0 for v in products)
    extended = [r+[0]*(width-old) for r in rows]
    for j, prod in enumerate(products.tolist(),old):
        extended.append([int(v)//p for v in prod]+[int(i==j) for i in range(size,width)])
    return extended


def validate_rows(rows, p, powers, width):
    assert len(rows)==width and all(len(r)==width for r in rows)
    assert all(sum(x*a for x,a in zip(r,powers))%p==0 for r in rows)
    assert abs(int(fmpz_mat(rows).det()))==p
    best = min(rows,key=grade)
    assert grade(best)>0
    return best


def reduce(exe, inp, folder, allowance):
    out_path, err_path = folder/"reducer.out", folder/"reducer.err"
    env = {**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","VECLIB_MAXIMUM_THREADS":"1"}
    start = time.monotonic()
    with inp.open("rb") as src, out_path.open("wb") as out, err_path.open("wb") as err:
        proc = subprocess.Popen([str(exe)],stdin=src,stdout=out,stderr=err,env=env,start_new_session=True)
        timed_out = False
        while True:
            pid, status, usage = os.wait4(proc.pid,os.WNOHANG)
            if pid:
                break
            left = allowance-(time.monotonic()-start)
            if left <= 0:
                try:
                    os.killpg(proc.pid,signal.SIGKILL)
                    timed_out = True
                except ProcessLookupError:
                    pass
                _,status,usage = os.wait4(proc.pid,0)
                break
            time.sleep(min(0.20,left))
        proc.returncode = os.waitstatus_to_exitcode(status)
    return out_path, dict(status="timeout" if timed_out else ("complete" if proc.returncode==0 else "error"),
           returncode=proc.returncode,wall_seconds=time.monotonic()-start,
           cpu_seconds=usage.ru_utime+usage.ru_stime,
           peak_rss_bytes=usage.ru_maxrss*(1 if sys.platform=="darwin" else 1024),
           stdout_bytes=out_path.stat().st_size,stderr_tail=err_path.read_text(errors="replace")[-260:])


def check_report(report, p, powers, cap, official_digest):
    n = report["rank"]
    assert n == len(powers)
    assert report["official_hnf_sha256"] == official_digest and report["target_approx_squared_cap"] == cap
    for stage in report["stages"]:
        vector = stage["best_section_word"]
        assert len(vector)==stage["section_rank"] and len(vector)<=n
        assert grade(vector)==stage["best_section_squared_grade"]>0
        assert sum(x*a for x,a in zip(vector,powers))%p==0
    best = min(report["stages"],key=lambda row:row["best_section_squared_grade"])
    assert best["best_section_squared_grade"]==report["best_verified_squared_grade"]
    assert (grade(best["best_section_word"])<=cap)==report["qualifies"]

    comparisons = report.get("shift_correlations", [])
    for extra in comparisons:
        source = next(s for s in report["stages"] if s["section_rank"] == extra["source_section_dimension"])
        assert extra["input_decompressed_sha256"] == source["returned_basis_sha256"]
        assert extra["official_hnf_sha256"] == official_digest and extra["rank"] == n
        v = extra["best_word"]
        assert 0 < len(v) <= report["final_section_rank"] and grade(v) == extra["best_squared_grade"] > 0
        assert sum(x*a for x,a in zip(v,powers))%p == 0 and (grade(v)<=cap) == extra["qualifies"]
        assert extra["initial_squared_grade"] == source["returned_best_squared_grade"]
    if "best_including_shift_correlations" in report:
        assert report["best_including_shift_correlations"] == min([report["best_verified_squared_grade"]]+
            [v["best_squared_grade"] for v in comparisons])
    if "equivalent_input_preparations" in report:
        final = next(s for s in report["stages"] if s["section_rank"] == report["final_section_rank"])
        for item in report["equivalent_input_preparations"]:
            assert item["input_basis_sha256"] == final["input_basis_sha256"]
            assert item["rank"] == n and item["final_rank"] == final["section_rank"]
            assert item["official_hnf_sha256"] == official_digest
            assert item["certified_abs_determinant"] == "P"
    for archive in report.get("replay_basis_archives", []):
        width = archive["section_rank"]
        path = Path(__file__).with_name(f"section-prefix{width}-rank{n}.gz")
        data = path.read_bytes()
        assert digest(data) == archive["compressed_sha256"]
        raw = gzip.decompress(data)
        stage = next(s for s in report["stages"] if s["section_rank"] == width)
        assert digest(raw) == stage["returned_basis_sha256"] == archive["decompressed_sha256"]
    if "best_verified_across_all_methods" in report:
        assert report["best_verified_across_all_methods"] == report["best_including_shift_correlations"]
        assert (report["best_verified_across_all_methods"] <= cap) == report["qualifies_across_all_methods"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank",type=int,choices=WIDTHS,required=True)
    parser.add_argument("--input-dir",type=Path)
    parser.add_argument("--flatter",type=Path,help="default-parameter flatter executable")
    parser.add_argument("--output-dir",type=Path,help="fresh directory for checkpoints")
    parser.add_argument("--seconds",type=int,default=1440)
    parser.add_argument("--verify",type=Path,help="verify the archived per-stage words without a reducer")
    args=parser.parse_args()
    if not __debug__ or args.seconds<1:
        raise ValueError("Enable assertions and supply a positive time limit")
    start=time.monotonic()
    n=args.rank
    p,powers,cap,member,official_digest=checked_input(n,args.input_dir)
    if args.verify:
        archived=json.loads(args.verify.read_text())
        report=next(r for r in archived if r["rank"]==n) if isinstance(archived,list) else archived
        check_report(report,p,powers,cap,official_digest)
        print(n,report.get("best_verified_across_all_methods", report["best_verified_squared_grade"]),
              report.get("qualifies_across_all_methods", report["qualifies"]))
        return
    if args.flatter is None or args.output_dir is None:
        parser.error("Supply --flatter and --output-dir for a measurement")
    exe=args.flatter.resolve()
    out=args.output_dir
    out.mkdir(parents=True,exist_ok=True)
    if (out/"result.json").exists():
        raise FileExistsError("Use a fresh output directory")
    report=dict(rank=n,member=member,official_hnf_sha256=official_digest,target_approx_squared_cap=cap,
        final_section_rank=WIDTHS[n][-1],elapsed_budget_seconds=args.seconds,
        protocol="Default flatter, one thread, successive prefix sections. Each completed output is checked for its whole determinant and congruences. After the first interrupted intermediate reducer try the final section directly. The clock begins before HNF verification; final validation and serialization are charged even if they finish after the search deadline.",
        environment=dict(platform=sys.platform,flatter_sha256=digest(exe.read_bytes()),
            source_sha256=digest(Path(__file__).read_bytes()),thread_environment="OMP/OPENBLAS/VECLIB=1"),
        stages=[])
    A=fmpz_mat([[p,0],[(-powers[1])%p,1]]).lll()
    rows=[list(map(int,r)) for r in A.tolist()]
    best=validate_rows(rows,p,powers,2)
    source=supplier(rows,p)
    report["stages"].append(dict(section_rank=2,status="complete",operation="FLINT two-row LLL",
        best_section_squared_grade=grade(best),best_section_word=best))
    report["best_verified_squared_grade"]=grade(best)
    report["qualifies"]=grade(best)<=cap
    save(out/"result.json",report)
    skip=False
    for idx,width in enumerate(WIDTHS[n]):
        final=width==WIDTHS[n][-1]
        if skip and not final:
            continue
        if time.monotonic()-start>=args.seconds:
            break
        stage_start=time.monotonic()
        full=extend(rows,source,width,p,powers)
        best=validate_rows(full,p,powers,width)
        inp=out/f"input-{width}.txt"
        raw=serialize(full)
        inp.write_bytes(raw)
        current=dict(section_rank=width,status="prepared",previous_section_rank=len(rows),
            correcting_prefix_rank=source[0].nrows(),setup_seconds=time.monotonic()-stage_start,
            input_basis_sha256=digest(raw),best_section_squared_grade=grade(best),best_section_word=best)
        report["stages"].append(current)
        report["best_verified_squared_grade"]=min(s["best_section_squared_grade"] for s in report["stages"])
        report["qualifies"]=report["best_verified_squared_grade"]<=cap
        save(out/"result.json",report)
        allowance=min(args.seconds-(time.monotonic()-start),float("inf") if final else LIMITS[idx])
        if allowance<=0:
            current["status"]="search_deadline_before_reducer"
            break
        path,stats=reduce(exe,inp,out,allowance)
        current.update(stats,allowance_seconds=allowance)
        if stats["status"]=="complete":
            raw=path.read_bytes()
            reduced=[[int(x) for x in re.findall(rb"-?\d+",s)] for s in re.findall(rb"\[([^\[\]]+)\]",raw)]
            b=validate_rows(reduced,p,powers,width)
            current["returned_best_squared_grade"]=grade(b)
            current["returned_basis_sha256"]=digest(raw)
            if grade(b)<grade(best):
                current.update(best_section_squared_grade=grade(b),best_section_word=b)
            (out/f"basis-{width}.gz").write_bytes(gzip.compress(raw,mtime=0))
            rows=reduced
            if width<=64:
                source=supplier(rows,p)
        else:
            skip=True
        current["stage_total_seconds"]=time.monotonic()-stage_start
        report["best_verified_squared_grade"]=min(s["best_section_squared_grade"] for s in report["stages"])
        report["qualifies"]=report["best_verified_squared_grade"]<=cap
        save(out/"result.json",report)
        print(n,width,stats["status"],current["best_section_squared_grade"].bit_length(),flush=True)
    report["total_wall_seconds"]=time.monotonic()-start
    report["total_reducer_cpu_seconds"]=sum(row.get("cpu_seconds",0) for row in report["stages"])
    report["largest_reducer_peak_rss_bytes"]=max((row.get("peak_rss_bytes",0) for row in report["stages"]),default=0)
    check_report(report,p,powers,cap,official_digest)
    save(out/"result.json",report)


if __name__=="__main__":
    main()
