"""Prove both occupied shells in the index-22,916,609 enlargement of zR.

Run python3 -B verify-enlarged-shells.py. Dependencies are the same as for
verify-two-shells.py. All builds and transient output use a temporary directory.
"""
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import shutil
import subprocess
import tempfile
import time

from flint import fmpz_mat
import numpy as np
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
N = 256
SCALE = 8192
WINDOW_CAP = 780_000_000
SECOND = 767_981_458


def load_checker(name):
    spec = importlib.util.spec_from_file_location(name, HERE/(name+".py"))
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    return checker


def check(condition, message):
    if not condition:
        raise ValueError(message)


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def window_prices(executable, data, first_checker):
    p, rho, sites = data["p"], data["rho"], data["pos"]
    basis = fmpz_mat(data["L"])
    metric = fmpz_mat(data["Q"])
    gram = basis*metric*basis.transpose()
    floating = np.asarray(gram.tolist(), dtype=float)/p**2
    proposal = np.rint(0.998*SCALE*np.linalg.cholesky(floating))
    triangle = fmpz_mat([[int(x) for x in row] for row in proposal])
    first_checker.positive(SCALE**2*gram - p**2*triangle*triangle.transpose())

    dimension = len(sites)
    check(all(triangle[i,j] == 0 for i in range(dimension) for j in range(i+1,dimension)),
          "nontriangular proposal")
    header = f"{dimension} {SCALE**2*WINDOW_CAP//N} 3000000000\n"
    body = "".join(" ".join(map(str,row[:i+1]))+"\n" for i,row in enumerate(triangle.tolist()))
    start_wall, start_cpu = time.monotonic(), child_cpu()
    result = subprocess.run([str(executable),"--half"], input=header+body,
                            text=True, capture_output=True, check=True, timeout=600)
    elapsed_wall, cpu = time.monotonic()-start_wall, child_cpu()-start_cpu
    denominator = p**2
    ceiling = WINDOW_CAP*denominator
    inverse = pow(rho, -sites[0], p)
    prices = {}
    rows = result.stdout.splitlines()
    for line in rows:
        coefficients = list(map(int,line.split()))
        check(len(coefficients)==dimension and any(coefficients), "invalid signed-half leaf")
        window = fmpz_mat([coefficients])*basis
        cost = N*int((window*metric*window.transpose())[0,0])
        if cost <= ceiling:
            tag = int(window[0,0])*inverse % p
            if tag:
                for scalar in (tag, -tag % p):
                    prices[scalar] = min(prices.get(scalar, ceiling), cost)

    # Fourier dominance, certified in verify.py, bounds the mean of the
    # N-scaled window prices over all signed orientations by the physical grade.
    # For an unlisted scalar every lift costs more than WINDOW_CAP. Using that
    # cap itself rounds the lower bound down. Antipodal tags are both counted.
    phases = [pow(rho,j,p) for j in range(2*N)]
    check(len(set(phases))==2*N and (p-1)%(2*N)==0, "incorrect signed period")
    unprocessed = set(prices)
    worst, touched, max_hits = WINDOW_CAP, 0, 0
    while unprocessed:
        seed = next(iter(unprocessed))
        orbit = {seed*phase % p for phase in phases}
        hits = orbit.intersection(prices)
        total = sum(prices.get(tag,ceiling) for tag in orbit)
        divisor = 2*N*denominator
        worst = min(worst, (total+divisor-1)//divisor)
        unprocessed.difference_update(hits)
        touched += 1
        max_hits = max(max_hits,len(hits))
    check((len(rows),len(prices),touched,max_hits)==(248,420,209,4),
          "window inventory differs")
    check(worst==779_078_696 and worst>SECOND, "nonprincipal floor differs")
    print(f"{int(result.stderr):,} signed-half visits, {len(rows)} raw leaves, "
          f"{len(prices)} low tags in {touched} of {(p-1)//(2*N):,} signed orbits. "
          f"Every nonprincipal word has squared grade at least {worst:,}. "
          f"Window tree {cpu:.3f} CPU seconds, {elapsed_wall:.3f} wall seconds.")


def main():
    if not __debug__:
        raise RuntimeError("run without Python optimization to enable the first-shell checks")
    first = load_checker("verify")
    principal = load_checker("verify-two-shells")
    packed = (HERE/"data.json.gz").read_bytes()
    check(hashlib.sha256(packed).hexdigest() ==
          "249df2d2de4950c3325f15222ec843546fccd6e5f1f39b7581862a4a6be35114", "window fixture differs")
    data = json.loads(gzip.decompress(packed))
    raw = (HERE/"two-shells.json").read_bytes()
    check(principal.digest(raw)==principal.FIXTURE_SHA, "principal fixture differs")
    fixture = json.loads(raw)
    modulus, powers = principal.check_organizer(fixture)
    check(modulus==data["P"] and powers[1]==data["r"], "organizer inputs differ")
    matching = [case for case in fixture["cases"] if case["word"]==data["x"]]
    check(len(matching)==1 and matching[0]["cap"]==SECOND, "generator or cap differs")
    with tempfile.TemporaryDirectory() as temp, threadpool_limits(1):
        work = Path(temp)
        first.E = work
        shutil.copyfile(HERE/"data.json.gz",work/"data.json.gz")
        for source in ("replay","two-shells"):
            subprocess.run(["c++","-std=c++17","-O3",str(HERE/(source+".cpp")),
                            "-o",str(work/source)],check=True)
        # Check the original HNF, exact enlargement index and 48-site Fourier
        # inequality, then the two principal shells in both coefficient orders.
        first.run()
        principal.verify_case(matching[0],modulus,powers,work/"two-shells")
        window_prices(work/"replay",data,first)
    print("The enlarged ideal has exactly 512 signed words at each of "
          "467,271,775 and 767,981,458.")


if __name__ == "__main__":
    main()
