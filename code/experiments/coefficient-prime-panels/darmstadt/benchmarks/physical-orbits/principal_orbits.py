"""Reconstruct the authenticated Darmstadt HNF and certify the signed first shell of xR."""
import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from flint import fmpz_mat, fmpz_poly
from scipy.linalg import cholesky, eigvalsh
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent


def rotation(word, k):
    return [-v for v in word[-k:]] + word[:-k] if k else word.copy()


def original_input(n, seed, P, root):
    """Hash the full canonical organizer response regenerated from its scalar kernel."""
    digest = hashlib.sha256()
    zero = [0] * n
    for j in range(n):
        row = zero.copy()
        row[0] = P if not j else -pow(root, j, P) % P
        if j:
            row[j] = 1
        digest.update((("[" if j == 0 else "") + "[" + " ".join(map(str, row)) + "]\n").encode())
    footer = [1] + [0] * (n - 1) + [1]
    digest.update((f"]\n{n} {2*n} {seed}\n[" + " ".join(map(str, footer)) + "]\n").encode())
    return digest.hexdigest()


def solve(case, kernel, seconds):
    n, seed = case["rank"], case["seed"]
    x, stride = case["word"], case["stride"]
    P, root = int(case["P"], 16), int(case["root"], 16)
    assert len(x) == n and n in (512, 1024) and math.gcd(stride, n) == 1
    assert P > 1 and pow(root, n, P) == P-1
    assert original_input(n, seed, P, root) == case["hnf_sha256"]
    assert sum(v * pow(root, i, P) for i, v in enumerate(x)) % P == 0
    field = fmpz_poly([1] + [0] * (n-1) + [1])
    norm = int(abs(field.resultant(fmpz_poly(x))))
    assert norm > P and norm % P == 0
    q = sum(v*v for v in x)
    assert q == case["squared_length"]
    orbit = [rotation(x, j) for j in range(n)]
    assert len({tuple(w) for w in orbit} | {tuple(-v for v in w) for w in orbit}) == 2*n
    order = [j*stride % n for j in range(n)]
    # The rotation operator is orthogonal. Its autocorrelation is symmetric,
    # and its nth power is -1.
    corr = [sum(a*b for a,b in zip(x,w)) for w in orbit]
    gram = fmpz_mat([[corr[abs(i-j)] for j in order] for i in order])
    floating = np.array(gram.tolist(), dtype=float)
    margin = min(float(eigvalsh(floating, subset_by_index=[0, 0])[0]) / 32, q*1e-7)
    shift = 36 - (q.bit_length()-1)//2
    numerator, denominator = 2**max(0,shift), 2**max(0,-shift)
    trial = np.rint(cholesky(floating-margin*np.eye(n), lower=True)*(numerator/denominator))
    triangle = fmpz_mat(trial.astype(np.int64).tolist())
    delta = gram*numerator**2 - triangle*triangle.transpose()*denominator**2
    for i, row in enumerate(delta.tolist()):
        assert row[i] >= sum(abs(v) for j,v in enumerate(row) if i!=j)
    T = [[int(v) for v in row[:i+1]] for i,row in enumerate(triangle.tolist())]
    assert all(row[-1] > 0 for row in T)
    cap = q*numerator**2//denominator**2
    maximum = math.isqrt(cap)//T[-1][-1]
    data = f"{n} {maximum} {cap}\n" + "".join(" ".join(map(str,row))+"\n" for row in T)
    proc = subprocess.run([str(kernel),str(seconds)],input=data,text=True,capture_output=True,check=True)
    lines = proc.stdout.splitlines()
    status,nodes,leaves = lines[-1].split()
    assert status=="complete" and int(leaves)==len(lines)-1
    representatives=[]
    for line in lines[:-1]:
        fields=line.split()
        assert fields[0]=="v" and len(fields)%2==1
        entries=[(int(i),int(v)) for i,v in zip(fields[1::2],fields[2::2])]
        word=[sum(v*orbit[order[i]][j] for i,v in entries) for j in range(n)]
        grade=sum(a*a for a in word)
        if grade<=q:
            representatives.append(entries)
    assert representatives==[[(n-1,1)]]
    return dict(rank=n,seed=seed,hnf_sha256=case["hnf_sha256"],squared_minimum=q,
                signed_firsts=2*n,principal_index_bits=(norm//P).bit_length(),
                nodes=int(nodes),minorant_leaves=int(leaves))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel",type=Path)
    parser.add_argument("--rank",type=int,choices=(512,1024))
    parser.add_argument("--seed",type=int,choices=(0,1))
    parser.add_argument("--seconds",type=int,default=240,help="wall-time guard per search")
    args=parser.parse_args()
    if not __debug__ or args.seconds<1:
        parser.error("Enable assertions and use a positive time limit.")
    bank=json.loads((HERE/"principal-orbits.json").read_bytes())
    with threadpool_limits(1):
        for case in bank:
            if args.rank in (None,case["rank"]) and args.seed in (None,case["seed"]):
                print(json.dumps(solve(case,args.kernel.resolve(),args.seconds)),flush=True)
