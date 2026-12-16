"""Verify the dilated rank-512 board-radius windows and replay the origin readouts.

In the installed scalar512 benchmark, run python3 -B verify-board.py. Otherwise
use --benchmarks DIR for the existing Darmstadt benchmarks directory. Requires
Python, NumPy, python-flint, threadpoolctl and a C++17 compiler named c++.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import tempfile
import time

from flint import fmpq_poly, fmpz_mat, fmpz_poly
import numpy as np
from threadpoolctl import threadpool_limits
from inputs import HERE, K, N, load_inputs, require, word_hash

M = 66
SITES = [13+7*j for j in range(M)]
SCALE = 16
UNIT = 1 << 22
PHI = fmpz_poly([1]+[0]*(N-1)+[1])


def cpu():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time()+children.ru_utime+children.ru_stime


def grade(v):
    return sum(c*c for c in v)


def nearest(a,d):
    return (2*a+d)//(2*d)


def center(a,d):
    return a-nearest(a,d)*d


def upper_root(a):
    r = math.isqrt(a)
    return r+(r*r<a)


def original_geometry(case):
    base,partner = case["x"],case["y"]
    period = fmpz_poly(base)*fmpz_poly([case["b"],-1]) % PHI
    P,B,d = case["P"],case["board"],case["index"]
    norm = int(PHI.resultant(period))
    require(norm==P*d,"dilated norm differs from base norm times b^512+1")
    one,inverse,_ = fmpq_poly(period).xgcd(fmpq_poly(PHI))
    rational = norm*(inverse%fmpq_poly(PHI))
    require(one==1 and rational.denom()==1,"nonintegral adjugate")
    adj = rational.numer()
    require(period*adj%PHI==fmpz_poly([norm]),"inverse does not recover the norm")
    raw = fmpz_poly(partner)*adj % PHI
    require(math.gcd(norm,*map(int,raw))==P,"partner has wrong additive order")
    num = [center(case["stride"]*(int(raw[i])//P),d) for i in range(N)]
    physical = period*fmpz_poly(num)%PHI
    require(math.gcd(d,*num)==1 and all(int(physical[i])%d==0 for i in range(N)),
            "strided generator does not have full order")
    require(sum((int(physical[i])//d)*pow(case["r"],i,P) for i in range(N))%P==0,
            "strided generator misses original HNF")
    midpoint = [v//2 for v in base]
    ambiguity = [grade(midpoint),grade([a-b for a,b in zip(base,midpoint)])]
    require(max(ambiguity)<=B and grade(base)>0,"base midpoint does not show ambiguity")

    # Row i maps a physical word to coefficient i of adj*word.
    coefficients = [int(adj[i]) for i in range(N)]
    rows = fmpz_mat([[coefficients[i-j] if j<=i else -coefficients[N+i-j] for j in range(N)]
                     for i in SITES])
    covariance = rows*rows.transpose()
    row_cost = grade(coefficients)
    require(16*B*row_cost<norm**2,"named lift is ambiguous at four times the board cap")
    normalized = np.asarray([[int(t)/norm**2 for t in row] for row in covariance.tolist()])
    triangle = fmpz_mat(np.rint(.991*SCALE*np.linalg.cholesky(np.linalg.inv(normalized))).astype(np.int64).tolist())
    check = triangle.transpose()*covariance*triangle
    require(max(sum(abs(t) for t in row) for row in check.tolist())<SCALE**2*norm**2,
            "reciprocal operator bound failed")
    return period,num,triangle,ambiguity


def make_form(num, d, triangle, width, cap):
    grid = 512*width
    direction = (fmpz_mat([[num[j] for j in SITES]])*triangle).entries()
    rounded = [nearest(grid*int(v),d) for v in direction]
    require(all(2*abs(grid*v-d*t)<=d for v,t in zip(direction,rounded)),"direction rounding failed")
    marker = grid*SCALE*math.isqrt(cap)//(4*width)
    raw = fmpz_mat([[grid*t for t in row]+[0] for row in triangle.tolist()]+[rounded+[marker]])
    # Include both direction rounding and one separately rounded translated center.
    R = upper_root(grid**2*SCALE**2*cap)+(upper_root(M*(width+1)**2)+1)//2
    bound = R**2+(width*marker)**2
    reduced,change = raw.lll(transform=True)
    require(change*raw==reduced and abs(change.det())==1,"invalid basis change")
    gram = reduced*reduced.transpose()
    proposal = np.asarray([[int(t)/bound for t in row] for row in gram.tolist()])
    lower = fmpz_mat(np.rint(.995*UNIT*np.linalg.cholesky(proposal)).astype(np.int64).tolist())
    require(all(lower[i,j]==0 for i in range(M+1) for j in range(i+1,M+1)),
            "invalid lower triangle")
    gap = UNIT**2*gram-bound*lower*lower.transpose()
    pivots,_,perm,rank = gap._fflu()
    require(rank==M+1 and perm==list(range(rank)) and all(pivots[i,i]>0 for i in range(rank)),
            "integer triangular lower bound failed")
    inv,den = reduced.inv().numer_denom()
    expected = fmpz_mat([[den*int(i==j) for j in range(M+1)] for i in range(M+1)])
    require(inv*reduced==expected,"reduced inverse differs")
    body = "".join(" ".join(map(str,row[:i+1]))+"\n" for i,row in enumerate(lower.tolist()))
    return dict(width=width,grid=grid,lower=lower,change=change,inv=inv,den=int(den),body=body)


def read_labels(form, origin, num, d, triangle, executable):
    # A candidate in this scalar window is origin+delta. Its grouped tuple
    # costs the norm of z*reduced + shift. Center shift/reduced modulo integers
    # before forming the integer triangular target, then undo that centering.
    initial = fmpz_mat([[center(origin*num[j],d) for j in SITES]])*triangle
    shift = [nearest(form["grid"]*int(v),d) for v in initial.entries()]+[0]
    a = (fmpz_mat([shift])*form["inv"]).entries()
    den = form["den"]
    whole = [nearest(int(v),den) for v in a]
    residual = fmpz_mat([[v-k*den for v,k in zip(a,whole)]])*form["lower"]
    target = [-nearest(int(v),den) for v in residual.entries()]
    require(all(abs(t)<2**50 for t in target),"affine target exceeds walker range")
    radius = (UNIT+(upper_root(M+1)+1)//2)**2
    packet = f"{M+1} {radius} 8000000\n"+form["body"]+" ".join(map(str,target))+"\n"
    run = subprocess.run([str(executable)],input=packet,text=True,capture_output=True,
                         check=True,timeout=180)
    labels = set()
    for line in run.stdout.splitlines():
        z = list(map(int,line.split()))
        require(len(z)==M+1,"invalid leaf")
        delta = sum((v-a)*int(form["change"][j,M]) for j,(v,a) in enumerate(zip(z,whole)))
        if abs(delta)<=form["width"]:
            labels.add(origin+delta)
    return labels,int(run.stderr)


def physical_labels(labels, case, period, num, cap):
    d,P,r = case["index"],case["P"],case["r"]
    powers = [pow(r,i,P) for i in range(N)]
    found = []
    for k in sorted(labels):
        candidate = period*fmpz_poly([center(k*v,d) for v in num])%PHI
        require(all(int(candidate[i])%d==0 for i in range(N)),"nonintegral scalar lift")
        w = [int(candidate[i])//d for i in range(N)]
        require(sum(a*t for a,t in zip(w,powers))%P==0,"original HNF failure")
        if grade(w)<=cap:
            found.append((grade(w),word_hash(w),w))
    return found


def verify(case, executable, include_words):
    start = cpu()
    seed,B,d = case["seed"],case["board"],case["index"]
    period,num,triangle,ambiguity = original_geometry(case)
    geometry_cpu = cpu()-start
    t = cpu()
    separated = make_form(num,d,triangle,2*K,4*B)
    labels,nodes = read_labels(separated,0,num,d,triangle,executable)
    require(labels=={0},"nonzero difference needs physical repricing")
    # Named-lift uniqueness through 4B implies the zero-label difference must be zero.
    require(physical_labels(labels,case,period,num,4*B)==[(0,word_hash([0]*N),[0]*N)],
            "zero-label difference did not decode as zero")
    separation_cpu = cpu()-t
    t = cpu()
    form = make_form(num,d,triangle,K,4*B)
    queries = [(int(q["center"],16),[(q["expected_q"],q["expected_sha"])]) for q in case["queries"]]
    for j in range(2):
        salt = f"prior-free-blind-{seed}-{j}".encode()
        key = int.from_bytes(hashlib.shake_256(salt).digest(850),"big")%d
        queries.append((2*K*nearest(key,2*K),[]))
    require(len({key for key,_ in queries})==len(queries),"overlapping requests")
    records = []
    for origin,expected in queries:
        require(origin%(2*K)==0,"low scalar bits were supplied")
        labels,count = read_labels(form,origin,num,d,triangle,executable)
        actual = physical_labels(labels,case,period,num,4*B)
        short = [(grade,digest) for grade,digest,_ in actual]
        require(short==expected,"returned origin word differs from held-back check")
        records.append(dict(nodes=count,words=actual if include_words else short))
    old_bits = (d//(case["b"]**N+1)).bit_length()
    return dict(seed=seed,board=B,base_and_dilated_index_bits=[old_bits,d.bit_length()],
                base_ambiguity_squared=ambiguity,separation_nodes=nodes,readout_cap=4*B,
                supplied_halfwidth=K,origin_queries=records,geometry_cpu_s=geometry_cpu,
                separation_cpu_s=separation_cpu,all_origin_reads_including_form_cpu_s=cpu()-t)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmarks",type=Path,default=HERE.parent)
    parser.add_argument("--include-words",action="store_true",help="include the recovered signed coefficients in JSON")
    args = parser.parse_args()
    start = cpu();wall = time.monotonic()
    cases = load_inputs(args.benchmarks)
    with tempfile.TemporaryDirectory() as temp,threadpool_limits(1):
        exe = Path(temp)/"affine"
        subprocess.run(["c++","-O3","-std=c++17",str(args.benchmarks/"rank256-enlargement/dyadic/affine.cpp"),
                        "-o",str(exe)],check=True)
        outcomes = []
        for case in cases:
            outcomes.append(verify(case,exe,args.include_words))
    print(json.dumps(dict(cases=outcomes,process_cpu_s=cpu()-start,wall_s=time.monotonic()-wall),indent=1))


if __name__=="__main__":
    main()
