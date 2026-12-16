"""Matched cold comparison at 2^24 scalar labels on both original rank-256 charts.

Run python3 -B compare-scalar-window.py next to the existing rank256-record-shell
files, or pass their directory as --benchmark-dir. JSON clocks go to stdout.
Compilation is timed separately. A new single-thread Python process runs each
chart and method, including all imports, original input checks and preparation.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
CAP = 31_197_725
LIMIT = 1 << 24
GRID = 1 << 40
DIM = 256


def check(ok, message):
    if not ok:
        raise ValueError(message)


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def timed(command, **kwargs):
    cpu, wall = child_cpu(), time.monotonic()
    proc = subprocess.run(command, check=True, capture_output=True, text=True, **kwargs)
    return proc, {"cpu_s":child_cpu()-cpu, "wall_s":time.monotonic()-wall}


def ceiling_sqrt(value):
    root = math.isqrt(value)
    return root + (root*root < value)


def grouped(helpers, basis, generator, numerators, denominator, executable):
    from flint import fmpz_mat
    import numpy as np
    triangle = helpers.triangular_bound(basis,helpers.spectrum_floor(generator))
    width = 40
    first = DIM-width
    scale = 256*LIMIT
    source = (numerators*triangle).entries()[first:]
    rounded = [(2*scale*int(v)+denominator)//(2*denominator) for v in source]
    check(all(2*abs(scale*v-denominator*t)<=denominator for v,t in zip(source,rounded)),
          "scalar reading rounding failed")
    marker = scale*helpers.SCALE*math.isqrt(CAP)//(4*LIMIT)
    raw = fmpz_mat([[scale*triangle[i,j] for j in range(first,DIM)]+[0]
                    for i in range(first,DIM)]+[rounded+[marker]])
    # A physical point through CAP projects to these last 40 readings. Across
    # the interval, scalar rounding adds at most LIMIT*sqrt(width)/2 in norm.
    radius = ceiling_sqrt(scale**2*helpers.SCALE**2*CAP)+(LIMIT*ceiling_sqrt(width)+1)//2
    squared = radius**2+(LIMIT*marker)**2
    reduced, change = raw.lll(transform=True)
    check(change*raw==reduced and abs(change.det())==1, "invalid reduction transform")
    gram = reduced*reduced.transpose()
    unit = 1 << 23
    scaled = np.asarray([[int(v)/squared for v in row] for row in gram.tolist()])
    lower = fmpz_mat(np.rint(.995*unit*np.linalg.cholesky(scaled)).astype(np.int64).tolist())
    check(all(lower[i,j]==0 for i in range(width+1) for j in range(i+1,width+1)),
          "nontriangular lower form")
    gap = unit**2*gram-squared*lower*lower.transpose()
    pivots,_,permutation,rank = gap._fflu()
    check(rank==width+1 and permutation==list(range(rank)) and all(pivots[i,i]>0 for i in range(rank)),
          "uncertified lower form")
    lines = [" ".join(map(str,row[:i+1])) for i,row in enumerate(lower.tolist())]
    packet = f"{width+1} {unit**2} 2500000\n"+"\n".join(lines)+"\n"
    proc,clock = timed([executable,"--half"],input=packet)
    check(not proc.stdout.strip(), "grouped ball contains a nonzero candidate")
    return dict(positive_labels=LIMIT, unexcluded=0, signed_half_nodes=int(proc.stderr),
                native_process=clock)


def streamed(generator, numerators, denominator, executable):
    from flint import acb, acb_poly, arb, ctx
    ctx.prec = 192
    polynomial = acb_poly(generator)
    frequencies = range(1,DIM,2)
    physical = [int((abs(polynomial(acb(arb(i)/DIM).exp_pi_i()))**2).lower().floor().unique_fmpz())
                for i in frequencies]
    filter_upper = [int(((2-2*(arb(2*i)/DIM).cos_pi())*GRID).upper().ceil().unique_fmpz())
                    for i in frequencies]
    # Certified min |u|² and min |u|²/|1−X²|² at the actual embeddings.
    weights = [min(physical), min(h*GRID//v for h,v in zip(physical,filter_upper) if v)]
    base = list(map(int,numerators.entries()))
    shift = [-v for v in base[-2:]]+base[:-2]
    sources = [base, [a-b for a,b in zip(base,shift)]]
    parts = [f"{CAP} 1 {LIMIT}"]
    for weight, exact in zip(weights,sources):
        rounded = [(2*GRID*v+denominator)//(2*denominator) for v in exact]
        check(all(2*abs(GRID*v-r*denominator)<=denominator for v,r in zip(exact,rounded)),
              "fixed-point filter rounding failed")
        parts.extend([str(weight)," ".join(str(v%GRID) for v in rounded)])
    packet = "\n".join(parts)+"\n"
    proc,clock = timed([executable],input=packet)
    counts, times = [line.split() for line in proc.stdout.splitlines()]
    check(counts[0]=="counts" and times[0]=="time","unexpected streamed output")
    first_visits,first_rejects,second_visits,second_rejects,kept = map(int,counts[1:])
    check([first_rejects,second_rejects,kept]==[LIMIT-1,1,0],"streamed interval differs")
    return dict(positive_labels=LIMIT,unexcluded=kept,coordinate_visits=[first_visits,second_visits],
                excluded_by_filter=[first_rejects,second_rejects],kernel_cpu_s=float(times[1]),
                kernel_wall_s=float(times[2]),native_process=clock)


def worker(args):
    start_cpu,start_wall = time.process_time(),time.monotonic()
    from flint import fmpz_mat
    from threadpoolctl import threadpool_limits
    spec = importlib.util.spec_from_file_location("shells",args.benchmark_dir/"verify-two-shells.py")
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    raw = (args.benchmark_dir/"two-shells.json").read_bytes()
    check(helpers.digest(raw)==helpers.FIXTURE_SHA, "wrong signed fixture")
    fixture = json.loads(raw)
    modulus,powers = helpers.check_organizer(fixture)
    case = fixture["cases"][args.chart]
    generator = case["word"]
    partner = fixture["cases"][1-args.chart]["word"]
    with threadpool_limits(1):
        rows = helpers.rotations(generator)
        check(all(sum(a*b for a,b in zip(w,powers))%modulus==0 for w in rows+[partner]),
              "source fails original HNF")
        basis = fmpz_mat(rows)
        target = fmpz_mat([partner])
        coords,den = basis.transpose().solve(target.transpose()).transpose().numer_denom()
        denominator = int(den)
        check(coords*basis==den*target and math.gcd(denominator,*map(int,coords.entries()))==1 and
              abs(basis.det())==modulus*denominator and denominator==int(case["principal_relative_index"],16),
              "input does not present the whole cyclic chart")
        if args.method=="grouped":
            result = grouped(helpers,basis,generator,coords,denominator,args.exe)
        else:
            result = streamed(generator,coords,denominator,args.exe)
    result.update(period=squared_grade(generator),method=args.method,
                  worker_formation_and_checks_cpu_s=time.process_time()-start_cpu,
                  worker_wall_excluding_native_s=time.monotonic()-start_wall-result["native_process"]["wall_s"])
    print(json.dumps(result))


def squared_grade(word):
    return sum(v*v for v in word)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark-dir",type=Path,default=HERE)
    parser.add_argument("--method",choices=["grouped","stream"],help=argparse.SUPPRESS)
    parser.add_argument("--chart",type=int,choices=[0,1],help=argparse.SUPPRESS)
    parser.add_argument("--exe",help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.method:
        worker(args)
        return
    env = {**os.environ,**{key:"1" for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS",
                                               "MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS")}}
    compiler = subprocess.check_output(["c++","--version"],text=True).splitlines()[0]
    report = dict(positive_labels=LIMIT,cap=CAP,compiler=compiler,compiler_flags=["-std=c++17","-O3"],
                  machine=platform.machine(),python=platform.python_version(),build={},runs=[])
    with tempfile.TemporaryDirectory() as tmp:
        programs = {"grouped":args.benchmark_dir/"replay.cpp","stream":HERE/"scalar-stream.cpp"}
        for method,source in programs.items():
            _, build = timed(["c++","-std=c++17","-O3",str(source),"-o",str(Path(tmp)/method)])
            build["source_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
            report["build"][method] = build
        for chart in (0,1):
            for method in ("grouped","stream"):
                proc, clock = timed([sys.executable,"-B",str(Path(__file__).resolve()),
                                    "--benchmark-dir",str(args.benchmark_dir.resolve()),"--chart",str(chart),
                                    "--method",method,"--exe",str(Path(tmp)/method)],env=env)
                result = json.loads(proc.stdout)
                result["cold_full_process_tree"] = clock
                report["runs"].append(result)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
