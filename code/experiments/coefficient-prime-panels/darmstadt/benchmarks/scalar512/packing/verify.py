"""Reconstruct and exhaust the two original rank-512 packing-radius scalar intervals."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from flint import fmpz_mat as Matrix, fmpz_poly as Poly
from threadpoolctl import threadpool_limits

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from inputs import load_inputs

SCALE = 8
UNIT = 1 << 23
RECEIPTS = json.loads((HERE / "receipts.json").read_text())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def nearest(a, d):
    return (2 * a + d) // (2 * d)


def ceil_root(a):
    return math.isqrt(a - 1) + 1 if a else 0


def product(row, matrix):
    return list(map(int, (Matrix([row]) * matrix).entries()))


def norm_adjugate(f, n):
    if n == 1:
        return int(f[0]), Poly([1])
    X = Poly([0, 1])
    even = Poly([f[2*j] for j in range(n//2)])
    odd = Poly([f[2*j+1] for j in range(n//2)])
    norm, child = norm_adjugate((even*even - X*odd*odd) % (X**(n//2)+1), n//2)
    return norm, ((even.inflate(2)-X*odd.inflate(2))*child.inflate(2)) % (X**n+1)


def source(case):
    n, x, y = case["n"], case["x"], case["y"]
    P, r = case["P"], case["r"]
    check(n == 512 and len(x) == len(y) == n and pow(r,n,P) == P-1, "organizer parameters")
    powers = [pow(r, j, P) for j in range(n)]
    h = hashlib.sha256(b"[")
    for i in range(n):
        row = [P if i == 0 else (-powers[i]) % P] + [int(i == j) for j in range(1,n)]
        h.update(("["+" ".join(map(str,row))+"]\n").encode())
    footer = f"]\n{n} {2*n} {case['seed']}\n[1" + " 0"*(n-1) + " 1]\n"
    h.update(footer.encode())
    check(h.hexdigest() == case["hnf"], "original HNF digest")
    check(all(sum(u*v for u,v in zip(z,powers)) % P == 0 for z in (x,y)), "signed membership")
    phi = Poly([1]+[0]*(n-1)+[1])
    N, adj = norm_adjugate(Poly(x),n)
    check(Poly(x)*adj % phi == Poly([N]) and int(phi.resultant(Poly(x))) == N, "period norm")
    a = Poly(y)*adj % phi
    check(math.gcd(N, *map(int,a)) == P, "partner has full scalar order")
    D = N//P
    v = [int(a[i])//P for i in range(n)]
    check(Poly(v)*Poly(x) % phi == D*Poly(y), "literal scalar identity")
    bar = Poly([adj[0]]+[-adj[n-i] for i in range(1,n)])
    return dict(case=case, phi=phi, N=N, D=D, v=v, powers=powers, adj=adj, corr=adj*bar % phi)


def schur(d, m):
    N = d["N"]
    C = Matrix([[int(d["corr"][abs(i-j)]) for j in range(m)] for i in range(m)])
    covariance = np.array([[int(e)/N**2 for e in row] for row in C.tolist()])
    T = Matrix(np.rint(.995*SCALE*np.linalg.cholesky(np.linalg.inv(covariance))).astype(np.int64).tolist())
    gram = T.transpose()*C*T
    check(max(sum(abs(int(v)) for v in row) for row in gram.tolist()) < N**2*SCALE**2, "physical Schur bound")
    return T


def model(d,T,K,B):
    m = T.nrows()
    Q = 256*K
    b = [nearest(Q*z,d["D"]) for z in product(d["v"][:m],T)]
    h = max(1, Q*SCALE*math.isqrt(B)//(4*K))
    A = Matrix([[Q*z for z in row]+[0] for row in T.tolist()] + [b+[h]])
    L,U = A.lll(transform=True)
    check(L == U*A and abs(U.det()) == 1, "augmented integral basis")
    radius = ceil_root(Q**2*SCALE**2*B) + ((K+1)*ceil_root(m)+1)//2
    W = radius**2+(K*h)**2
    gram = L*L.transpose()
    g = np.array([[int(v)/W for v in row] for row in gram.tolist()])
    lower = Matrix(np.rint(.995*UNIT*np.linalg.cholesky(g)).astype(np.int64).tolist())
    factor,_,perm,rank = (UNIT**2*gram-W*lower*lower.transpose())._fflu()
    check(rank == m+1 and perm == list(range(rank)) and all(factor[i,i]>0 for i in range(rank)), "tree minorant")
    return L,U,[[int(v) for v in row[:i+1]] for i,row in enumerate(lower.tolist())]


def tariff(lower):
    n = len(lower)
    radius = UNIT+(ceil_root(n)+1)//2
    bins = 16384
    states, nodes = {0:1}, 1
    for i in reversed(range(n)):
        pivot = lower[i][i]
        check(pivot>0, "positive diagonal")
        max_ordinal = 2*radius//pivot
        charges = [bins*((k*pivot+1)//2)**2//radius**2 for k in range(max_ordinal+1)]
        nxt = {}
        for spent,count in states.items():
            for charge in charges:
                total = spent+charge
                if total > bins:
                    break
                nxt[total] = nxt.get(total,0)+count
        nodes += sum(nxt.values())
        states = nxt
    return nodes


def walk(d,T,form,K,B,c,target):
    L,U,lower = form
    n = len(lower)
    N,D = d["N"],d["D"]
    adj = d["adj"]
    observation = Poly(target)*adj % d["phi"]
    frac = [((c%D)*(v%D)%D)*(N//D)-int(observation[i]) for i,v in enumerate(d["v"])]
    centered = [z-nearest(z,N)*N for z in frac[:n-1]]
    center = [nearest(256*K*z,N) for z in product(centered,T)]+[0]
    rational = L.transpose().solve(Matrix([center]).transpose()).transpose()
    numerator,den = rational.numer_denom()
    check(numerator*L == den*Matrix([center]), "exact affine center")
    den = int(den)
    offsets = [nearest(int(v),den) for v in numerator.entries()]
    rem = [int(v)-den*a for v,a in zip(numerator.entries(),offsets)]
    shift = [nearest(sum(rem[i]*lower[i][j] for i in range(j,n)),den) for j in range(n)]
    radius = UNIT+(ceil_root(n)+1)//2
    labels, nodes = set(), 0
    coeff = [0]*n
    column = [int(U[i,n-1]) for i in range(n)]

    def visit(i, left, current):
        nonlocal nodes
        nodes += 1
        if i < 0:
            k = sum((v-a)*u for v,a,u in zip(coeff,offsets,column))
            if abs(k) <= K:
                labels.add(c+k)
            return
        root = math.isqrt(left)
        t, a = lower[i][i],current[i]
        for v in range(-((root+a)//t), (root-a)//t+1):
            coeff[i] = v
            visit(i-1,left-(a+t*v)**2,[s+v*w for s,w in zip(current[:i],lower[i][:i])])
    visit(n-1,radius**2,shift)
    return labels,nodes


def lift(d,k,target,B):
    N = d["N"]
    check(4*B*int(d["corr"][0]) < N**2, "unique physical rounding")
    case = d["case"]
    phi = d["phi"]
    f = (k*Poly(case["y"])-Poly(target))*d["adj"] % phi
    physical = Poly(case["x"])*Poly([int(f[i])-nearest(int(f[i]),N)*N for i in range(512)]) % phi
    check(all(int(physical[i])%N == 0 for i in range(512)), "integral physical return")
    e = [int(physical[i])//N for i in range(512)]
    w = [a+b for a,b in zip(e,target)]
    check(sum(a*b for a,b in zip(w,d["powers"])) % case["P"] == 0, "returned word membership")
    return w if sum(v*v for v in e)<=B else None


def verify(case):
    start = time.process_time()
    d = source(case)
    rec = RECEIPTS[str(case["seed"])]
    B, y = rec["packing"], case["y"]
    check(d["D"].bit_length() == rec["index_bits"], "full relative index")
    check([sum(v*v for v in z) for z in (case['x'],y)] == rec['grades'], "signed source grades")
    zeros = [0]*512
    target = list(y)
    target[0] += 1
    trials = []
    for m,bits,cap,expected in ((64,128,B,66),(96,256,B,rec["exact_pivot_visit_bound"]),(96,257,4*B,None)):
        T = schur(d,m)
        K = 1<<bits
        form = model(d,T,K,cap)
        bound = tariff(form[2]) if expected else None
        if expected:
            check(bound<=expected, "all-target visit tariff")
        missing,nodes = walk(d,T,form,K,cap,0,zeros)
        check(missing == {0}, "nonzero projected scalar at origin")
        check(lift(d,0,zeros,cap)==zeros, "origin physical fiber")
        tests = {"origin":nodes}
        if expected:
            keys,nodes = walk(d,T,form,K,cap,K+1,target)
            check(keys=={1} and lift(d,1,target,cap)==y, "endpoint physical plant")
            tests["endpoint"] = nodes
        trials.append(dict(m=m,bits=bits,all_center_visits=bound,signed_visits=tests))
    return dict(seed=case["seed"],trials=trials,cpu_seconds=time.process_time()-start)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmarks",type=Path)
    parser.add_argument("--seed",type=int,choices=(0,1))
    args=parser.parse_args()
    ceilings = json.loads((args.benchmarks / "cumulative-packing" / "volume_radial.json").read_bytes())["512"]["ceilings"]
    check(ceilings == [RECEIPTS[str(seed)]["packing"] for seed in (0,1)], "published packing ceilings")
    with threadpool_limits(1):
        for case in load_inputs(args.benchmarks):
            if args.seed is None or args.seed==case["seed"]:
                print(json.dumps(verify(case)),flush=True)
