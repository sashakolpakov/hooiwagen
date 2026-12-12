"""Certify the full ball through a ramified-flag incumbent using two real halves.

Run `python3 experiments/ramified_flag_certificate.py` from the repository root.
Requires Python 3 and PARI/GP (`gp` on PATH). The sole data file is the public
list of {id,G,J} inputs. Select a different rank-one case with --case.

For v the shortest LLL column of the indicated flag layer, write the rational
ambient space as v K^+ + i v K^+, where i = J^(n/2). In coordinates on their
common projection C the input lattice is {(c,d): c-Hd in A}, from column HNF.
The two legs are orthogonal with the same form. Rotation by i puts the shorter
leg second, and negation chooses its sign. Enumerate that leg through half the
incumbent energy and enumerate its matching affine A-coset through the remaining
energy. Every interval endpoint is computed with rational arithmetic and an
integer square root. Enumeration cost depends on the input and is reported.
"""

import argparse
from collections import Counter
import json
from pathlib import Path
import signal
import subprocess
from time import perf_counter


PUBLIC_INPUTS = Path(__file__).with_name("acquisition_inputs.json")

# PARI's Gram-LLL proposes coordinates and the initial cap. These choices never
# prune a branch. We verify its basis transformations and both LDL identities.
CHECKER = r"""
checkedlll(H)={
  my(U=qflllgram(H));
  if(denominator(U)!=1 || abs(matdet(U))!=1,error("invalid LLL coordinates"));
  U
};
checkedldl(H)={
  my(T=qfgaussred(H),A=matrix(m,m,i,j,if(i==j,1,if(i<j,T[i,j],0))));
  my(diag=vector(m,i,T[i,i]));
  if(vecmin(diag)<=0 || A~*matdiagonal(diag)*A!=H,error("invalid rational LDL"));
  T
};
bounds(off,allowance)={
  my(b=denominator(off),a=numerator(off),r=sqrtint(floor(allowance*b^2)));
  [ceil((-r-a)/b),floor((r-a)/b)]
};
affine(level,slack)={
  tailNodes[level+1]++;
  if(level==0,
    my(c=A*(zc+w),d=U*zd,word=back*concat(c,d),energy=cap-slack);
    if(denominator(word)!=1 || word~*G*word!=energy,error("invalid pulled-back word"));
    if(word==0,zeroHits++;return());
    listput(hits,[energy,Vec(word),numerator(leg),denominator(leg)]);return()
  );
  my(off=w[level]+sum(j=level+1,m,tailLDL[level,j]*(zc[j]+w[j])));
  my(pivot=tailLDL[level,level],ends=bounds(off,slack/pivot));
  for(k=ends[1],ends[2],zc[level]=k;affine(level-1,slack-pivot*(k+off)^2))
};
projected(level,slack)={
  shortNodes[level+1]++;
  if(level==0,
    my(j=1);while(j<=m && zd[j]==0,j++);
    if(j<=m && zd[j]<0,return());
    states++;leg=cap/2-slack;w=shifts*zd;w=w-round(w);
    if(progress && states%1024==0,
      print([1,states,vecsum(shortNodes),vecsum(tailNodes),#hits])
    );
    my(before=#hits,workBefore=vecsum(tailNodes));
    affine(m,cap-leg);
    if(#hits>before,productive++);
    maxTail=max(maxTail,vecsum(tailNodes)-workBefore);
    return()
  );
  my(off=sum(j=level+1,m,shortLDL[level,j]*zd[j]));
  my(pivot=shortLDL[level,level],ends=bounds(off,slack/pivot));
  for(k=ends[1],ends[2],zd[level]=k;projected(level-1,slack-pivot*(k+off)^2))
};
run()={
  n=matsize(G)[1];m=n/2;
  my(Id=matid(n));
  if(n<2 || hammingweight(n)!=1 || G!=G~ || J^n!=-Id || J~*G*J!=G,error("rank-one dyadic action"));
  my(flag=mathnf((Id-J)^depth),candidates=flag*checkedlll(flag~*G*flag));
  if(abs(matdet(flag))!=2^depth,error("flag index"));
  my(energies=vector(n,k,candidates[,k]~*G*candidates[,k]));
  cap=vecmin(energies);if(cap<=0,error("nonpositive incumbent"));
  my(col=1);while(energies[col]!=cap,col++);
  my(v=candidates[,col],orbit=matrix(n,n));orbit[,1]=v;
  for(k=2,n,orbit[,k]=J*orbit[,k-1]);
  my(Qreal=matrix(m,n,i,j,if(i==1,j==1,((j==i)-(j==n-i+2))/2)));
  my(Ereal=matrix(n,m,i,j,if(j==1,i==1,(i==j)-(i==n-j+2))));
  my(Y=Qreal*orbit^-1,den=denominator(Y),C=mathnf(den*Y)/den);
  my(X=C^-1*Y,Xi=-X*J^m,coords=matconcat([X;Xi]));
  if(denominator(coords)!=1 || mathnf(X)!=matid(m) || mathnf(Xi)!=matid(m),error("projected image"));
  back=coords^-1;
  my(P=orbit*Ereal*C,form=P~*G*P);
  if(X~*form*X+Xi~*form*Xi!=G || Xi*J^m!=X,error("orthogonal quarter-turn"));
  my(glue=mathnf(coords),D=glue[1..m,1..m],H=glue[1..m,m+1..n],basisChange=back*glue);
  if(denominator(basisChange)!=1 || abs(matdet(basisChange))!=1,error("coset parametrization"));
  if(glue[m+1..n,1..m]!=matrix(m,m) || glue[m+1..n,m+1..n]!=matid(m),error("second projection"));
  U=checkedlll(form);A=D*checkedlll(D~*form*D);shifts=A^-1*H*U;
  shortLDL=checkedldl(U~*form*U);tailLDL=checkedldl(A~*form*A);
  zd=vector(m)~;zc=vector(m)~;hits=List();zeroHits=0;
  shortNodes=vector(m+1);tailNodes=vector(m+1);states=0;productive=0;maxTail=0;
  if(progress,print([0,cap,abs(matdet(orbit)),abs(matdet(D))]));
  projected(m,cap/2);
  if(zeroHits!=1 || 2*states-1!=shortNodes[1],error("orientation or zero count"));
  print([col,Vec(v),cap,abs(matdet(orbit)),abs(matdet(D)),shortNodes,tailNodes,states,productive,maxTail,Vec(hits)])
};
iferr(run(),E,print(E);quit(1));
"""


def gp_matrix(rows):
    n = len(rows)
    if any(len(row) != n or any(type(x) is not int for x in row) for row in rows):
        raise ValueError("Expected a square integer matrix")
    return "[" + ";".join(",".join(map(str, row)) for row in rows) + "]"


def apply_matrix(matrix, word):
    return tuple(sum(a*b for a, b in zip(row, word)) for row in matrix)


def orbit(action, word, order):
    words = []
    for _ in range(order):
        words.append(word)
        word = apply_matrix(action, word)
    if word != words[0] or len(set(words)) != order:
        raise ArithmeticError("Incorrect orbit length")
    return words


class CpuLimitReached(Exception):
    def __init__(self, signum, progress):
        super().__init__(f"GP process reached its CPU limit (signal {signum})")
        self.signum = signum
        self.progress = progress


def certify(case, depth, cpu_limit=None, include_minima=False):
    gram, action = case["G"], case["J"]
    n = len(gram)
    if len(action) != n or not 0 <= depth < n:
        raise ValueError("Invalid action dimensions or flag depth")
    src = (f"G={gp_matrix(gram)};J={gp_matrix(action)};depth={depth};"
           f"progress={int(cpu_limit is not None)};\n")
    options = {}
    if cpu_limit is not None:
        import resource
        if type(cpu_limit) is not int or cpu_limit <= 0:
            raise ValueError("Use a positive integer CPU limit")
        options["preexec_fn"] = lambda: resource.setrlimit(resource.RLIMIT_CPU, (cpu_limit, cpu_limit))
    start = perf_counter()
    gp = subprocess.run(["gp", "-q", "-f", "-s", "256M"], input=src+CHECKER,
                        text=True, capture_output=True, **options)
    if cpu_limit is not None and gp.returncode in (-signal.SIGXCPU, -signal.SIGKILL):
        raise CpuLimitReached(-gp.returncode, [json.loads(line) for line in gp.stdout.splitlines()])
    if gp.returncode or gp.stderr:
        raise RuntimeError((gp.stderr+"\n"+gp.stdout).strip())
    (col, v, cap, orbit_index, glue_index, proj_nodes, tail_nodes, states,
     productive, max_tail, hits) = json.loads(gp.stdout.splitlines()[-1])

    # Complete the oriented list using only quarter turns. In particular, this
    # equality check cannot turn a single observed witness into a claimed orbit.
    v = tuple(v)
    incumbent_orbit = orbit(action, v, 2*n)
    exponent = {w: j for j, w in enumerate(incumbent_orbit)}
    ball = {}
    raw = {}
    for energy, word, num, den in hits:
        word = tuple(word)
        if word in raw or not 0 <= 2*num <= cap*den:
            raise ArithmeticError("Duplicate witness or excess projected energy")
        raw[word] = (energy, num, den)
        quarter_turns = orbit(action, word, 2*n)[::n//2]
        for w in quarter_turns:
            check_energy = sum(a*b for a, b in zip(w, apply_matrix(gram, w)))
            if check_energy != energy or not 0 < energy <= cap:
                raise ArithmeticError("Incorrect original energy")
            ball[w] = energy
    if not ball or not set(incumbent_orbit) <= ball.keys():
        raise ArithmeticError("Incomplete reconstructed ball")
    # Verify that every entire signed scalar orbit appears after quarter turns.
    shells = Counter(ball.values())
    unseen = set(ball)
    while unseen:
        w = min(unseen)
        signed_orbit = orbit(action, w, 2*n)
        if any(ball.get(u) != ball[w] for u in signed_orbit):
            raise ArithmeticError("Incomplete scalar orbit in reconstructed ball")
        unseen.difference_update(signed_orbit)

    minimum = min(shells)
    report = {
        "case": case["id"], "degree": n, "flag_depth": depth, "flag_index": 2**depth,
        "flag_column_one_based": col, "incumbent": cap, "incumbent_word": v,
        "incumbent_orbit_index": orbit_index, "half_degree": n//2,
        "projection_glue_index": glue_index, "projected_points_including_zero": proj_nodes[0],
        "affine_cosets_searched_after_sign": states,
        "coset_calls_with_nonzero_witnesses": productive,
        "max_nodes_in_one_affine_call": max_tail, "zero_words": 1,
        "oriented_nonzero_witnesses": len(raw),
        "oriented_incumbent_rotation_exponents": sorted(exponent[w] for w in raw if w in exponent),
        "incumbent_rotations_recovered_by_quarter_turns": sum(w in ball for w in exponent),
        "strictly_shorter_nonzero_words": sum(count for q, count in shells.items() if q < cap),
        "full_nonzero_shell_counts_through_incumbent": dict(sorted(shells.items())),
        "certified_minimum": minimum, "certified_minimizer": next(w for w in ball if ball[w] == minimum),
        "projected_nodes_by_remaining_dimension": proj_nodes,
        "affine_nodes_by_remaining_dimension": tail_nodes, "projected_nodes": sum(proj_nodes),
        "affine_nodes": sum(tail_nodes), "total_enumeration_nodes": sum(proj_nodes)+sum(tail_nodes),
        "elapsed_seconds": round(perf_counter()-start, 3),
    }
    if include_minima:
        report["minimum_words"] = sorted(w for w in ball if ball[w] == minimum)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=PUBLIC_INPUTS)
    parser.add_argument("--case", default="fresh-nonfree-2")
    parser.add_argument("--depth", type=int, default=3)
    args = parser.parse_args()
    matches = [case for case in json.loads(args.inputs.read_text()) if case["id"] == args.case]
    if len(matches) != 1:
        parser.error("Pass exactly one public case ID")
    print(json.dumps(certify(matches[0], args.depth), indent=2))


if __name__ == "__main__":
    main()
