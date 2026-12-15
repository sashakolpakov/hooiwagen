"""Certify the complete first shell of an embedded principal ideal from a checked generator."""
import argparse
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

from flint import fmpz_mat

from dyadic_tower import read_input


def rotate(row):
    return (-row[-1], *row[:-1])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("source",type=Path,help="tower result with a best_word, or a recorded run with a generator")
    parser.add_argument("form",type=Path)
    parser.add_argument("kernel",type=Path)
    parser.add_argument("--seconds",type=int,default=240)
    args=parser.parse_args()
    if not __debug__ or args.seconds<=0:
        parser.error("enable assertions and choose a positive time limit")
    sys.set_int_max_str_digits(0)
    start=time.monotonic()
    n,modulus,root,official=read_input(args.instance)
    source=json.loads(args.source.read_text())
    w=source["best_word"] if "best_word" in source else source["generator"]
    assert len(w)==n and any(w) and all(isinstance(a,int) for a in w)
    powers=[pow(root,i,modulus) for i in range(n)]
    assert sum(a*p for a,p in zip(w,powers))%modulus==0
    step=math.gcd(n,*(i for i,v in enumerate(w) if v))
    child=tuple(w[::step])
    d=len(child)
    orbit=[child]
    for _ in range(d-1):
        orbit.append(rotate(orbit[-1]))
    assert rotate(orbit[-1])==tuple(-a for a in child)
    matrix=fmpz_mat(orbit)
    child_index=abs(int(matrix.det()))
    parent_index,rem=divmod(child_index**step,modulus)
    assert rem==0 and parent_index>=1
    gram=matrix*matrix.transpose()
    cap=sum(a*a for a in child)
    # G/T-H has diagonal >=d and off-diagonal absolute entries <1.
    scale=max(1,(cap+(1<<26)-1)//(1<<26))
    relaxed=[[int(gram[i,j])//scale-d*int(i==j) for j in range(d)] for i in range(d)]
    cap_small=cap//scale
    payload=str(d)+"\n"+"\n".join(" ".join(map(str,row)) for row in relaxed)+"\n"
    desc=subprocess.check_output([str(args.form.resolve())],input=payload,text=True,timeout=120)
    prep=time.monotonic()-start
    query=f"{d} {cap_small} {args.seconds}\n"+desc
    result=subprocess.run([str(args.kernel.resolve())],input=query,text=True,capture_output=True,check=True,
                          timeout=args.seconds+60)
    status,nodes,leaves,walk=result.stderr.splitlines()[0].split()
    hist=list(map(int,result.stderr.splitlines()[1].split()))
    assert len(hist)==d+1 and sum(hist)==int(nodes)
    costs={}
    coeffs=[tuple(map(int,line.split())) for line in result.stdout.splitlines()]
    assert len(coeffs)==int(leaves)
    for v in coeffs:
        assert len(v)==d
        word=tuple(map(int,(fmpz_mat([v])*matrix).tolist()[0]))
        cost=sum(a*a for a in word)
        if 0<cost<=cap:
            costs[v]=cost
            costs[tuple(-a for a in v)]=cost
    ledger=dict(rank=n,official_sha256=official,generator=w,generator_grade=cap,child_rank=d,orthogonal_copies=step,
                child_index=str(child_index),principal_index_bits=parent_index.bit_length(),gram_scale=str(scale),
                relaxed_cap=cap_small,status=status,nodes=int(nodes),leaves=int(leaves),nodes_by_depth=hist,
                setup_seconds=prep,walk_seconds=float(walk))
    if status=="complete":
        assert costs
        best=min(costs.values())
        signed=sorted(k for k,q in costs.items() if q==best)
        # A shortest word has one occupied orthogonal copy.
        encode=json.dumps(signed,separators=(",",":")).encode()
        axes={tuple(sign*int(k==j) for k in range(d)) for j in range(d) for sign in [-1,1]}
        matches=set(signed)==axes
        ledger.update(squared_minimum=best,child_signed_count=len(signed),parent_signed_count=step*len(signed),
                      equals_signed_generator_rotations=matches,child_multiplier_shell_sha256=hashlib.sha256(encode).hexdigest())
        if not matches:
            ledger["child_multipliers"]=signed
    for key in ("squared_minimum","child_multiplier_shell_sha256","parent_signed_count","nodes"):
        if key in source:
            assert ledger.get(key)==source[key], key
    ledger["total_seconds"]=time.monotonic()-start
    print(json.dumps(ledger,indent=2))


if __name__=="__main__":
    main()
