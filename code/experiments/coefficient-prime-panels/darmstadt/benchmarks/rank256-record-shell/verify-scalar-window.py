"""Check the two original rank-256 scalar intervals and their distinct rotated classes.

Place this script next to two-shells.json, verify-two-shells.py and replay.cpp,
or pass their directory as --benchmark-dir. Requires NumPy, python-flint,
threadpoolctl and a C++17 compiler named c++.
"""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import resource
import subprocess
import tempfile
import time

import numpy as np
from flint import fmpz_mat
from threadpoolctl import threadpool_limits

CAP = 31_197_725
LIMIT = 1 << 64
SUFFIX = 68
DIM = 256
SCALE = 1 << 21


def check(condition, message):
    if not condition:
        raise ValueError(message)


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def squared_norm(vector):
    return sum(x*x for x in vector)


def certify_collisions(numerator, denominator):
    # X*y/u modulo R is rho*y/u modulo R. Recover rho from a unit
    # coefficient and check the identity at every physical coordinate.
    shifted = [-numerator[-1], *numerator[:-1]]
    slot = next(i for i,v in enumerate(numerator) if math.gcd(v, denominator)==1)
    rho = shifted[slot]*pow(numerator[slot], -1, denominator) % denominator
    check(all((b-rho*a)%denominator==0 for a,b in zip(numerator,shifted)),
          "rotation has the wrong quotient action")
    check(pow(rho,DIM,denominator)==denominator-1 and denominator>2*LIMIT,
          "wrong signed rotation order or interval")

    for shift in range(1,DIM):
        residue = pow(rho,shift,denominator)
        # This full 2D basis consists of the solutions v == rho^shift u
        # modulo D. Lagrange reduction makes the first row a shortest vector.
        a, b = (1,residue), (0,denominator)
        while True:
            if squared_norm(b)<squared_norm(a):
                a,b = b,a
            length = squared_norm(a)
            dot = a[0]*b[0]+a[1]*b[1]
            if 2*abs(dot)<=length:
                break
            multiplier = (2*dot+length)//(2*length)
            b = (b[0]-multiplier*a[0],b[1]-multiplier*a[1])
        check(abs(a[0]*b[1]-a[1]*b[0])==denominator and
              all((v-residue*u)%denominator==0 for u,v in (a,b)),
              "collision lattice differs")
        check(length<=squared_norm(b) and 2*abs(dot)<=length and length>2*LIMIT**2,
              "possible intersection of rotated addresses")
    # Shifts 256 through 511 are negatives of shifts 0 through 255.
    # For shift 0, no two different positive keys are equal or opposite.
    return 2*DIM*LIMIT


def condition(helpers, rows, relative, denominator, spectral_floor):
    # This transform only conditions the subsequent exact physical test.
    triangle = helpers.triangular_bound(rows, spectral_floor)
    first = DIM-SUFFIX
    q = 512*LIMIT
    coordinates = (relative*triangle).entries()[first:]
    rounded = [(2*q*int(v)+denominator)//(2*denominator) for v in coordinates]
    marker = q*helpers.SCALE*math.isqrt(CAP)//(4*LIMIT)
    proxy = fmpz_mat([[q*triangle[i,j] for j in range(first,DIM)]+[0]
                      for i in range(first,DIM)] + [rounded+[marker]])
    reduced, change = proxy.lll(transform=True)
    check(change*proxy==reduced and abs(change.det())==1, "invalid basis change")
    return change


def exact_triangle(head, tail_and_partner, change, partner_grade):
    # D/d is the Gram matrix after the free physical head is projected out.
    head_gram = head*head.transpose()
    cross = tail_and_partner*head.transpose()
    solution, d = head_gram.solve(cross.transpose()).numer_denom()
    check(head_gram*solution==d*cross.transpose() and d>0, "head solve differs")
    D = d*(tail_and_partner*tail_and_partner.transpose())-cross*solution
    check(D==D.transpose() and 0<=D[SUFFIX,SUFFIX]<=d*partner_grade,
          "failed projection of signed partner at its attained grade")

    # For a feasible tuple (tail coefficients, k), the left physical Gram
    # costs <= CAP and k^2 <= LIMIT^2. The marker makes the test positive definite.
    gram = (16*LIMIT**2)*D
    gram[SUFFIX,SUFFIX] += CAP*d
    gram = change*gram*change.transpose()
    radius = 17*CAP*d*LIMIT**2

    # Certify a convenient small integer matrix below the rational Gram.
    # Rounding each entry to a grid of step 1/grid gives error norm <= dim/(2*grid).
    dim = SUFFIX+1
    grid = 1<<56
    rounded = fmpz_mat(dim,dim,[(2*grid*int(v)+int(radius))//(2*int(radius))
                                for v in gram.entries()])
    check(all(2*abs(radius*t-grid*g)<=radius for t,g in zip(rounded.entries(),gram.entries())),
          "entry rounding exceeded its bound")
    identity = fmpz_mat([[int(i==j) for j in range(dim)] for i in range(dim)])
    lower = 2*rounded-dim*identity
    proposal = np.linalg.cholesky(np.asarray(rounded.tolist(),dtype=float)/grid)
    triangle = fmpz_mat(np.rint(.997*SCALE*proposal).astype(np.int64).tolist())
    gap = SCALE**2*lower-2*grid*triangle*triangle.transpose()
    factors, _, perm, rank = gap._fflu()
    check(rank==dim and perm==list(range(dim)) and all(factors[i,i]>0 for i in range(dim)),
          "integer triangular lower bound failed")
    check(all(triangle[i,i]>0 for i in range(dim)) and
          all(triangle[i,j]==0 for i in range(dim) for j in range(i+1,dim)),
          "invalid triangular shape")
    return triangle


def verify_chart(helpers, case, partner, modulus, powers, executable):
    start = time.process_time()
    generator = case["word"]
    natural = helpers.rotations(generator)
    ordered = [natural[(31*i+17)%DIM] for i in range(DIM)]
    rows = fmpz_mat(ordered)
    for word in (generator, partner):
        for sign in (-1,1):
            check(sum(sign*t*v for t,v in zip(word,powers))%modulus==0,
                  "signed original word fails the organizer HNF")
    # Solve in both physical coordinates (for the interval) and the natural
    # rotation order (recoverable from the same row permutation).
    target = fmpz_mat([partner])
    coordinates, d = rows.transpose().solve(target.transpose()).transpose().numer_denom()
    d = int(d)
    check(coordinates*rows==d*target and math.gcd(d,*map(int,coordinates.entries()))==1,
          "the rational coordinates don't reconstruct the partner")
    check(d==int(case["principal_relative_index"],16) and abs(rows.det())==modulus*d,
          "the additive period does not have the full principal index")
    original = [0]*DIM
    for i,v in enumerate(coordinates.entries()):
        original[(31*i+17)%DIM] = int(v)
    distinct = certify_collisions(original,d)

    # Zero scalar. If an integral multiplier c can occur then ||c||^2 <= s.
    # Its support has size <= s; Gershgorin on any such correlation submatrix
    # excludes the nonzero multipliers at this cap.
    spectral_floor = helpers.spectrum_floor(generator)
    support = CAP//spectral_floor
    grade = squared_norm(generator)
    largest_cross = max(abs(sum(x*y for x,y in zip(generator,w))) for w in natural[1:])
    check(grade-max(0,support-1)*largest_cross>CAP, "zero scalar needs a larger proof")
    transform = condition(helpers,rows,coordinates,d,spectral_floor)
    triangle = exact_triangle(fmpz_mat(ordered[:-SUFFIX]),fmpz_mat(ordered[-SUFFIX:]+[partner]),
                              transform,squared_norm(partner))
    formation = time.process_time()-start

    header = f"{SUFFIX+1} {SCALE**2} 20000000\n"
    lines = [" ".join(map(str,row[:i+1])) for i,row in enumerate(triangle.tolist())]
    start = child_cpu()
    result = subprocess.run([str(executable)], input=header+"\n".join(lines)+"\n",
                            text=True,capture_output=True,timeout=180,check=True)
    tree = child_cpu()-start
    leaves = [list(map(int,line.split())) for line in result.stdout.splitlines()]
    check(leaves==[[0]*(SUFFIX+1)], "nonzero projected tuple needs exact repricing")
    print(f"Period grade {grade}; excluded {distinct} distinct nonzero classes. "
          f"{int(result.stderr):,} signed visits, {formation:.3f} setup CPU seconds, "
          f"{tree:.3f} tree CPU seconds. The signed partners at grade "
          f"{squared_norm(partner)} pass the projected physical bound.",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark-dir",type=Path,default=Path(__file__).resolve().parent)
    source = parser.parse_args().benchmark_dir
    spec = importlib.util.spec_from_file_location("shells",source/"verify-two-shells.py")
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    raw = (source/"two-shells.json").read_bytes()
    check(helpers.digest(raw)==helpers.FIXTURE_SHA, "wrong original fixture")
    fixture = json.loads(raw)
    modulus,powers = helpers.check_organizer(fixture)
    check(len(fixture["cases"])==2, "need both generator directions")
    with tempfile.TemporaryDirectory() as directory, threadpool_limits(1):
        exe = Path(directory)/"window-tree"
        subprocess.run(["c++","-std=c++17","-O3",str(source/"replay.cpp"),"-o",str(exe)],check=True)
        for j,case in enumerate(fixture["cases"]):
            verify_chart(helpers,case,fixture["cases"][1-j]["word"],modulus,powers,exe)


if __name__ == "__main__":
    main()
