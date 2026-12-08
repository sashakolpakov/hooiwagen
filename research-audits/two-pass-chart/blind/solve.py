"""Recover a small systematic Gaussian-integer chart from the three public matrices."""
import argparse
import hashlib
import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from sympy import Matrix

DIM = 4
ROOT = Path(__file__).resolve().parent


def primitive_vectors(cap, canonical_sign):
    out = []
    for w in itertools.product(range(-cap, cap+1), repeat=DIM):
        mass = sum(map(abs, w))
        if not 0 < mass <= cap or math.gcd(*w) != 1:
            continue
        if canonical_sign and next(x for x in w if x) < 0:
            continue
        out.append((mass, w))
    return [np.array(w, dtype=np.int64) for _, w in sorted(out)]


def determinant3(A):
    a,b,c = A[0]
    d,e,f = A[1]
    g,h,i = A[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def det_adjugate(A):
    rows = A.tolist()
    cof = []
    for j in range(4):
        row = []
        for k in range(4):
            minor = [[rows[x][y] for y in range(4) if y != k]
                     for x in range(4) if x != j]
            row.append((-1)**(j+k)*determinant3(minor))
        cof.append(row)
    det = sum(a*c for a,c in zip(rows[0],cof[0]))
    return det, np.array(cof,dtype=np.int64).T


def orbit(z, J):
    return np.column_stack((z,J@z))


def systematic_pairs(cap, J0):
    """Group full candidate systematic matrices by absolute determinant."""
    pos, anysign = primitive_vectors(cap,True), primitive_vectors(cap,False)
    first = [orbit(z,J0) for z in pos]
    second = [orbit(z,J0) for z in anysign]
    groups = {}
    singular = 0
    for i,A0 in enumerate(first):
        for j,A1 in enumerate(second):
            d,adj = det_adjugate(np.column_stack((A0,A1)))
            if d == 0:
                singular += 1
                continue
            groups.setdefault(abs(d),[]).append((adj*int(np.sign(d)),i,j))
    batches = {d:(np.stack([row[0] for row in rows]),
                  [(i,j) for _,i,j in rows]) for d,rows in groups.items()}
    return pos,anysign,batches,singular


def absolute_max(A):
    return max(abs(int(A.min())),abs(int(A.max())))


def lift_ball(B,H,m):
    """B maps systematic coordinates to written coordinates. Enumerate physical words."""
    B = Matrix(B.tolist())
    F = Matrix(H[2:,:2].tolist())
    accepted = set()
    for z in itertools.product(range(-m,m+1),repeat=4):
        if sum(x*x for x in z)>m*m:
            continue
        x,y = Matrix(z[:2]),Matrix(z[2:])
        residual = y-F*x
        if any(int(c)%m for c in residual):
            continue
        accepted.add(tuple(map(int,B*x.col_join(residual/m))))
    return accepted


def direct_ball(G,m):
    """Independent sphere traversal on the original Gram using exact LDL."""
    L,diagonal = Matrix(G.tolist()).LDLdecomposition(hermitian=False)
    result = set()
    z = [0]*4

    def visit(k,left):
        if k<0:
            result.add(tuple(z))
            return
        center = -sum(Fraction(L[i,k])*z[i] for i in range(k+1,4))
        d = Fraction(diagonal[k,k])
        radius2 = left/d
        radius = math.isqrt(radius2.numerator//radius2.denominator)+1
        floor = center.numerator//center.denominator
        for a in range(floor-radius,floor+radius+1):
            remaining = left-d*(a-center)**2
            if remaining>=0:
                z[k]=a
                visit(k-1,remaining)
    visit(3,Fraction(m))
    return result


def solve(G,J,J0):
    """The input consists solely of these public integer matrices."""
    identity = np.eye(4,dtype=np.int64)
    assert all(A.shape==(4,4) and absolute_max(A)<100000 for A in (G,J,J0))
    assert np.array_equal(J@J,-identity) and np.array_equal(J0@J0,-identity)
    assert Matrix(J.tolist()).T*Matrix(G.tolist())*Matrix(J.tolist()) == Matrix(G.tolist())
    assert np.array_equal(J0,np.array([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]))
    summary = {"status":"declined","caps":[]}
    for cap in (1,2,3):
        written = primitive_vectors(cap,True)
        a0,a1,batches,singular = systematic_pairs(cap,J0)
        stats = {"cap":cap, "written_primitive_sign_reps":len(written),
                 "systematic_pairs_precomputed":len(a0)*len(a1),
                 "singular_systematic_pairs":singular, "written_pairs_examined":0,
                 "singular_written_pairs":0,"determinant_matched":0,
                 "unimodular":0,"scale_guard":0,"graph_accepted":0}
        summary["caps"].append(stats)
        Q = [orbit(z,J) for z in written]
        for wi,wj in itertools.combinations(range(len(written)),2):
            stats["written_pairs_examined"]+=1
            U = np.column_stack((Q[wi],Q[wj]))
            d = abs(det_adjugate(U)[0])
            if not d:
                stats["singular_written_pairs"]+=1
                continue
            if d not in batches:
                continue
            adj,index = batches[d]
            assert 4*absolute_max(U)*absolute_max(adj)<2**62
            numerator = U@adj
            stats["determinant_matched"]+=len(index)
            where = np.flatnonzero(np.all(numerator%d==0,axis=(1,2)))
            if not len(where):
                continue
            transforms = numerator[where]//d
            stats["unimodular"]+=len(where)
            assert 16*absolute_max(G)*absolute_max(transforms)**2<2**62
            H = transforms.transpose((0,2,1))@G@transforms
            m = H[:,2,2]
            keep = ((m>=2)&(m<=5)&(H[:,3,3]==m)&(H[:,2,3]==0))
            stats["scale_guard"]+=int(keep.sum())
            for j in np.flatnonzero(keep):
                chart = H[j]
                F = chart[2:,:2]
                modulus = int(m[j])
                assert 2*absolute_max(F)**2+1<2**62
                assert modulus*absolute_max(chart)<2**62
                if (not np.array_equal(F@J0[:2,:2],J0[2:,2:]@F)
                    or not np.array_equal(modulus*chart[:2,:2],
                                          np.eye(2,dtype=np.int64)+F.T@F)):
                    continue
                stats["graph_accepted"]+=1
                B = transforms[j]
                # Recheck the batch result with unbounded integer arithmetic.
                C, GG, JJ, RR = map(lambda A: Matrix(A.tolist()), (B,G,J,J0))
                assert C.det() in (-1,1) and JJ*C==C*RR
                assert C.T*GG*C==Matrix(chart.tolist())
                i,k = index[where[j]]
                assert np.array_equal(B@a0[i],written[wi])
                assert np.array_equal(B@a1[k],written[wj])
                reached = lift_ball(B,chart,modulus)
                direct = direct_ball(G,modulus)
                assert reached==direct and (0,0,0,0) in reached
                histogram = {}
                for point in reached:
                    x = Matrix(point)
                    grade = int((x.T*GG*x)[0])
                    histogram[grade]=histogram.get(grade,0)+1
                digest = hashlib.sha256(json.dumps(sorted(reached)).encode()).hexdigest()
                summary.update(status="certified", modulus=modulus, F=F.tolist(),
                   systematic_to_written=B.tolist(), written=[written[wi].tolist(),written[wj].tolist()],
                   systematic=[a0[i].tolist(),a1[k].tolist()], ball_histogram=histogram,
                   full_ball_sha256=digest)
                return summary
    return summary


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public",type=Path,nargs="+")
    args=parser.parse_args()
    output=[]
    for path in args.public:
        started=time.monotonic()
        obj=json.loads(path.read_text())
        assert set(obj)=={"G","J","J0"}
        row=solve(*(np.array(obj[k],dtype=np.int64) for k in ("G","J","J0")))
        row.update(fixture=path.name,seconds=round(time.monotonic()-started,4))
        output.append(row)
    print(json.dumps(output,indent=2))
