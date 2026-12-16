"""Verify the exact held-out list thresholds and both original rank-512 board examples."""
import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

import numpy as np
from flint import fmpz_mat as Matrix
from threadpoolctl import threadpool_limits

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
WITNESSES = json.loads((HERE / "witnesses.json").read_bytes())


def check(ok, explanation):
    if not ok:
        raise ValueError(explanation)


def dot(a, b):
    return sum(u*v for u, v in zip(a, b, strict=True))


def dist(a, b):
    return sum((u-v)**2 for u, v in zip(a, b, strict=True))


def rotate(a, k):
    return [-v for v in a[-k:]] + a[:-k] if k else list(a)


def digest(data):
    return hashlib.sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


def nearest(v):
    return (2*v.numerator+v.denominator)//(2*v.denominator)


def target(name, center):
    masks = [int(WITNESSES[name][k],16) for k in ("up_mask","down_mask")]
    up, down = masks
    check(up & down == 0 and all(m.bit_length()<=len(center) for m in masks), "invalid rounding masks")
    return [nearest(q)+((up>>i)&1)-((down>>i)&1) for i,q in enumerate(center)]


def literal(case, points, observation, expected):
    """Translate the unmodified signed arrays to the nonzero full-order label one."""
    y, P = case["y"], case["P"]
    t = [a+b for a,b in zip(y,observation)]
    words = [[a+b for a,b in zip(y,w)] for w in points]
    powers = [pow(case["r"],j,P) for j in range(len(y))]
    check(len({tuple(w) for w in words})==len(words), "duplicate board word")
    check(all(any(w) and dot(w,powers)%P==0 for w in words), "word fails original HNF")
    distances = [dist(t,w) for w in words]
    check(distances==expected, "literal signed distances")
    return dict(label=1, target_sha256=digest(t), signed_sha256=list(map(digest,words)), distances=distances)


def held_out(case, benchmarks):
    x = case["x"]
    zero = [0]*len(x)
    mu = dot(x,x)
    w, s = rotate(x,136), rotate(x,256)
    nu = dist(x,w)
    shell = json.loads((benchmarks/"high-rank-shells"/"second-512-results.json").read_bytes())
    check((mu,nu)==(shell["first"],shell["second"]), "two-shell grades")
    for vector, q in ((x,mu),([a-b for a,b in zip(x,w)],nu)):
        orbit = sorted(tuple(sign*a for a in rotate(vector,j)) for j in range(len(x)) for sign in (-1,1))
        check(len(set(orbit))==shell["signed_counts"][str(q)]==1024, "signed shell count")
        check(digest(orbit)==shell["signed_set_sha256"][str(q)], "signed shell digest")

    three = max(WITNESSES["three"]["distances"])
    four = max(WITNESSES["four"]["distances"])
    real = Fraction(mu*mu,4*mu-nu)
    weight = Fraction(mu,4*mu-nu)
    middle = 1-2*weight
    check(0<middle<weight and weight**2*nu+2*weight*middle*mu==real, "triangle weights")
    check(real+weight*middle*(nu-mu)>three, "unresolved non-first side")
    check(mu%2==1 and nu>3*four and 3*(nu+mu)>16*four, "non-square gap")
    attaining = []
    perpendicular = []
    for j in range(len(x)):
        row = rotate(x,j)
        if j:
            inner = abs(dot(row,x))
            if inner==0:
                perpendicular.append(j)
            else:
                check(mu+inner>2*four, "unresolved skew square")
        for sign in (-1,1):
            if j==0 and sign==1:
                continue
            other = [sign*a for a in row]
            side = dist(x,other)
            check(side>=nu, "first-edge color condition")
            if side!=nu:
                check(real+weight**2*(side-nu)>three, "unresolved triangle angle")
                continue
            c = [weight*(a+b) for a,b in zip(x,other)]
            check(dist(c,zero)==dist(c,x)==dist(c,other)==real, "real triangle center")
            rounding = sum((u-nearest(u))**2 for u in c)
            check(math.ceil(real+rounding+middle)==three, "integral triangle lower")
            attaining.append((j,sign))
    check(attaining==[(136,1),(376,-1)] and perpendicular==[256], "threshold shapes")
    diagonal = [a+b for a,b in zip(x,s)]
    odd = sum(v%2 for v in diagonal)
    check(Fraction(mu,2)+Fraction(odd,4)+1==four and dot(x,s)==0, "integral square lower")
    check(three<=case["board"]<Fraction(mu,2), "board multiplicity split")
    tri = literal(case,[zero,x,w],target("three",[weight*(a+b) for a,b in zip(x,w)]),
                  WITNESSES["three"]["distances"])
    square = literal(case,[zero,x,s,diagonal],target("four",[Fraction(a,2) for a in diagonal]),
                     WITNESSES["four"]["distances"])
    return dict(seed=1,board=case["board"],max_board_list=3,real=[str(real),str(Fraction(mu,2))],
                integral=[three,four],board_triangle=tri,four_at_its_threshold=square)


def primary(case, benchmarks):
    x = case["x"]
    n, B = len(x), case["board"]
    zero = [0]*n
    s = rotate(x,n//2)
    diag = [a+b for a,b in zip(x,s)]
    observation = [a//2 for a in diag]
    points = [zero,x,s,diag]
    proof = literal(case,points,observation,WITNESSES["primary_distances"])
    check(max(proof["distances"])<=B, "primary board witness")
    # Cover every candidate around the integral observation by a triangle about diag/2.
    skew = sum((2*t-a)**2 for t,a in zip(observation,diag))
    cap = B+(skew+3)//4+math.isqrt(B*skew)+1
    corr = [dot(x,rotate(x,i)) for i in range(n)]
    gram = Matrix([[corr[abs(i-j)] for j in range(n)] for i in range(n)])
    scale = 1<<26
    floating = (np.array(gram.tolist(),float)-35_000_000*np.eye(n))/cap
    lower = Matrix(np.rint(scale*np.linalg.cholesky(floating)).astype(np.int64).tolist())
    gap = scale**2*gram-cap*lower*lower.transpose()
    slack = min(int(row[i])-sum(abs(int(v)) for j,v in enumerate(row) if i!=j)
                for i,row in enumerate(gap.tolist()))
    check(slack>=scale**2 and all(lower[i,i]>0 for i in range(n)), "affine Gram minorant")
    # The same inequality certifies gram >= I. Any true coefficient is below the external clamp.
    check(math.isqrt(cap)+2<1<<44, "coefficient clamp too small")
    triangle = [2*int(v) for v in lower.entries()]
    shift = [-int(lower[0,j]+lower[n//2,j]) for j in range(n)]
    request = " ".join(map(str,triangle))+f"\n0 {4*scale**2} "+" ".join(map(str,shift))+"\n"
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        exe, hits = tmp/"walk", tmp/"hits"
        subprocess.run(["c++","-O3","-std=c++17",str(benchmarks/"high-rank-shells"/"sparse_tree.cpp"),"-o",str(exe)],check=True)
        run = subprocess.run([str(exe),str(n),"affine","100000000","120",str(hits)],input=request,
                             text=True,capture_output=True,check=True,timeout=150)
        fields = run.stdout.split()
        check(len(fields)==6 and fields[0]=="0" and fields[3]=="0","incomplete full affine traversal")
        leaves = hits.read_text().splitlines()
        check(int(fields[2])==len(leaves), "missing leaf")
    # This kernel suppresses its zero coefficient leaf; price it explicitly.
    through = {tuple(zero)} if dist(zero,observation)<=B else set()
    for leaf in leaves:
        items = [int(v) for v in leaf.split()]
        check(items[0]==0 and len(items)%2==1, "invalid affine leaf")
        z = [0]*n
        for j,v in zip(items[1::2],items[2::2]):
            z = [a+v*b for a,b in zip(z,rotate(x,j))]
        if dist(z,observation)<=B:
            through.add(tuple(z))
    check(through==set(map(tuple,points)), "unexpected full same-class list")
    return dict(seed=0,board=B,named_board_list=proof,complete_affine_visits=int(fields[1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmarks",type=Path,default=HERE.parent.parent)
    args = parser.parse_args()
    sys.path.insert(0,str(args.benchmarks/"scalar512"))
    from inputs import load_inputs
    start = time.process_time()
    wall = time.monotonic()
    cases = load_inputs(args.benchmarks)
    # Reuse the packing reader's authenticated proof that y has order [I:xR].
    path = args.benchmarks/"scalar512"/"packing"/"verify.py"
    spec = importlib.util.spec_from_file_location("scalar_packing",path)
    packing = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(packing)
    for case in cases:
        check(packing.source(case)["D"]>1, "nonzero label one")
    with threadpool_limits(1):
        result = [primary(cases[0],args.benchmarks), held_out(cases[1],args.benchmarks)]
    used = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(json.dumps(dict(cases=result,cpu_seconds=time.process_time()-start+used.ru_utime+used.ru_stime,
                          wall_seconds=time.monotonic()-wall)))


if __name__ == "__main__":
    main()
