"""Check full-ideal lower bounds from the published cofactor and a real norm."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import time
from fractions import Fraction
from pathlib import Path

from flint import fmpz, fmpz_mat

HERE = Path(__file__).resolve().parent
PUBLIC_CLASS = "b89f53de10c026f5cd004dff540bc4adf1a70c668ed9b8ecc23f24f305ba6c69"
SCALE = 1 << 40

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def input_hnf(path, cases):
    wire = path.read_bytes()
    record = next((row for row in cases if row["official"] == sha(wire)), None)
    if record is None:
        raise ValueError("Unknown official HNF")
    n = record["n"]
    lines = wire.splitlines()
    def integers(s):
        return list(map(int, re.findall(rb"-?\d+", s)))
    assert integers(b" ".join(lines[n:])) == [n,2*n,0,1]+[0]*(n-1)+[1]
    first = []
    for j,line in enumerate(lines[:n]):
        row = integers(line)
        assert row[1:] == [int(i==j) for i in range(1,n)]
        first.append(row[0])
    P = first[0]
    root = -first[1]%P
    value = 1
    for a in first[1:]:
        value = value*root%P
        assert (value+a)%P == 0
    assert value*root%P == P-1
    return record,P,root

def image_radius(n,m,B,N):
    d = n//2
    g = d//m
    a = Fraction(int(fmpz(N*SCALE**d).root(d)), SCALE)
    assert 0 < a <= B and a**d <= N
    def possible(s):
        y = Fraction(s,SCALE)
        return y*((m-y)/(m-1))**(m-1) >= (a/B)**m
    lo,hi = SCALE,m*SCALE
    while hi-lo>1:
        mid=(lo+hi)//2
        if possible(mid):
            lo=mid
        else:
            hi=mid
    assert possible(lo) and not possible(hi)
    U=Fraction(hi,SCALE)
    L=sum(U**i for i in range(g))
    bound=2*U*(B/a-1)*L**2*B**(2*g)
    return B**g, bound.numerator//bound.denominator

def evaluation(P,r,n,m):
    t=pow(r,n//(2*m),P)
    assert pow(t,2*m,P)==P-1
    return [1]+[(pow(t,i,P)+pow(t,-i,P))%P for i in range(1,m)]

def centered(a,P):
    return (a+P//2)%P-P//2

def enumerate_ball(rows,T,R):
    m=rows.nrows()
    col=fmpz_mat(m,1,[rows[i,0] for i in range(m)])
    gram=2*rows*rows.transpose()-col*col.transpose()
    aug=[row+[T*col[i,0]] for i,row in enumerate(gram.tolist())]
    aug.append([T*v for v in col.entries()]+[fmpz(T)**2])
    # The fraction-free elimination stores the triangular system for the
    # integer coefficient search. No GS coefficient is rounded.
    last=fmpz(1)
    for k in range(m):
        pivot=aug[k][k]
        assert pivot>0
        for i in range(k+1,m+1):
            for j in range(k+1,i+1):
                aug[i][j],rem=divmod(pivot*aug[i][j]-aug[i][k]*aug[j][k],last)
                assert rem == 0
        last=pivot
    assert aug[m][m]==0
    nodes=leaves=0
    def visit(i,budget,b):
        nonlocal nodes,leaves
        nodes+=1
        if i<0:
            leaves+=1
            return
        s=aug[i][i]
        previous=aug[i-1][i-1] if i else 1
        allowance=budget*previous
        span=allowance.isqrt()
        lo=int(-((span-b[i])//s))
        hi=int((span+b[i])//s)
        for c in range(hi,lo-1,-1):
            cost=(s*c-b[i])**2
            q,remainder=divmod(allowance-cost,s)
            assert q>=0 and remainder==0
            visit(i-1,q,[b[j]-c*aug[i][j] for j in range(i)])
    visit(m-1,fmpz(R)*last,aug[m][:m])
    return nodes,leaves

def check(path,upstream,only_scalar):
    start=time.process_time()
    cases=json.loads((HERE/"params.json").read_bytes())
    item,P,r=input_hnf(path,cases)
    n=item["n"]
    public=next(row for row in upstream if row["official_sha256"]==item["official"])
    C=public["cofactor_lower"]
    assert C==17049090 and public["rank"]==n
    B=item["scalar_cap"]
    T,R=image_radius(n,32,B,P*C)
    k=int(item["scalar"],16)
    v=[centered(k*a,P) for a in evaluation(P,r,n,32)]
    assert 2*centered(k*T,P)**2 > R*(v[0]**2+sum(x*x for x in v))
    result=dict(rank=n,official=item["official"],public_cofactor=C,scalar_floor=B+1)
    if not only_scalar:
        B=item["tree_cap"]
        T,R=image_radius(n,64,B,P*C)
        raw=(HERE/item["basis"]).read_bytes()
        assert sha(raw)==item["basis_sha256"]
        rows=fmpz_mat(json.loads(gzip.decompress(raw)))
        ev=evaluation(P,r,n,64)
        assert rows.nrows()==rows.ncols()==64 and abs(rows.det())==P
        assert all(sum(x*y for x,y in zip(row,ev))%P==0 for row in rows.tolist())
        nodes,leaves=enumerate_ball(rows,T,R)
        assert nodes==item["nodes"] and leaves==0
        result.update(whole_floor=B+1,nodes=nodes,leaves=leaves)
    result["cpu"]=time.process_time()-start
    return result

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    sys.set_int_max_str_digits(0)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_class_receipt",type=Path)
    parser.add_argument("hnf",nargs="+",type=Path)
    parser.add_argument("--only-scalar",action="store_true")
    args=parser.parse_args()
    public=args.public_class_receipt.read_bytes()
    if sha(public)!=PUBLIC_CLASS:
        raise ValueError("Expected the public d042663f class receipt")
    print(json.dumps([check(path,json.loads(public),args.only_scalar) for path in args.hnf],indent=2))
