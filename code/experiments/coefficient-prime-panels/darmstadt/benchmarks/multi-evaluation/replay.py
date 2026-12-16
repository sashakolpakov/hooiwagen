"""Exact child enumeration and input-wide inexpensive-packet coset lower bounds."""
from pathlib import Path
import hashlib
import json
import gzip
import time
import math
import argparse
from flint import fmpz
from canonical import evaluation_hnf
from child import closed_ball, root_lattice

def encode(x):
    return json.dumps(x,separators=(',',':')).encode()
def digest(b):
    return hashlib.sha256(b).hexdigest()
def cost(w):
    return sum(x*x for x in w)

def cheap(D, powers, p):
    prices={}
    visited=0
    def walk(start,left,v,maximum):
        nonlocal visited
        visited+=1
        if v:
            key=pow(v,32,p)
            prices[key]=min(prices.get(key,D+1),D-left)
        for i in range(start,16):
            for a in range(1,min(maximum,math.isqrt(left))+1):
                delta=a*powers[i]
                walk(i+1,left-a*a,(v+delta)%p,maximum)
                walk(i+1,left-a*a,(v-delta)%p,maximum)
    for a in range(1,math.isqrt(D)+1):
        walk(1,D-a*a,a,a)
    return prices,visited

def verify_winners(n,p,beta,a,child_shell,mu,output):
    k=n//16
    all_roots=[pow(a,1+32*j,p) for j in range(k)]
    assert len(set(all_roots))==k and all(pow(r,k,p)==beta and pow(r,n,p)==p-1 for r in all_roots)
    checked=all_roots[:-1]; m=len(checked)
    powers=[[pow(r,i,p) for i in range(n)] for r in checked]
    f=[1]
    for r in checked:
        f=[((f[j-1] if j else 0)-r*(f[j] if j<len(f) else 0))%p for j in range(len(f)+1)]
    H=evaluation_hnf(n,f,p);assert math.prod(w[j] for j,w in enumerate(H))==p**m
    assert math.prod(checked[j]-checked[i] for j in range(m) for i in range(j))%p
    for j in range(n-m):
        tail=H[j][n-m:]
        assert all((pw[j]+sum(c*t for c,t in zip(tail,pw[n-m:])))%p==0 for pw in powers)
    for j in range(n-m,n):
        assert H[j]==[p*int(i==j) for i in range(n)]
    hdata=encode(H)
    (output/f'hnf-{n}.json.gz').write_bytes(gzip.compress(hdata,compresslevel=1,mtime=0))
    # Serialize lexicographically sorted signed original vectors without a large list of Python ints on disk.
    shell=[]
    for w in child_shell:
        for j in range(k):
            v=[0]*n;v[j::k]=w
            terms=[(i,x) for i,x in enumerate(v) if x]
            assert sum(x*x for _,x in terms)==mu
            assert all(sum(x*pw[i] for i,x in terms)%p==0 for pw in powers)
            shell.append(v)
    shell.sort()
    assert all(x!=y for x,y in zip(shell,shell[1:]))
    data=encode(shell)
    (output/f'shell-{n}.json.gz').write_bytes(gzip.compress(data,compresslevel=1,mtime=0))
    return dict(k=k,required_checks=m,rank=n,min_squared=mu,firsts=len(shell),
                checked_roots=checked,omitted=all_roots[-1],
                determinant=f'{p}^{m}',hnf_sha256=digest(hdata),shell_sha256=digest(data),
                verified_first_evaluations=len(shell)*m)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True,
                        help='new directory for complete signed shells, HNFs, and the replay receipt')
    if not __debug__:
        parser.error("Run with assertions enabled.")
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=False)
    expected = json.loads(Path(__file__).with_name('expected.json').read_text())

    started=time.monotonic()
    p=2**41+1
    while not fmpz(p).is_prime():p+=2048
    for seed in range(2,p):
        z=pow(seed,(p-1)//2048,p)
        if pow(z,1024,p)==p-1:break
    beta=pow(z,64,p)
    assert pow(beta,16,p)==p-1
    powers=[pow(beta,j,p) for j in range(16)]
    child=root_lattice(16,[beta],p)
    red=child.lll();assert red.hnf()==child.hnf()
    rows=[[int(c) for c in w] for w in red.tolist()]
    cap=min(map(cost,rows))
    ball,nodes=closed_ball(rows,cap)
    assert all(sum(x*y for x,y in zip(w,powers))%p==0 for w in ball)
    mu=min(cost(w) for w in ball if any(w))
    shell=sorted(w for w in ball if cost(w)==mu)
    cs=time.monotonic()-started
    pending={256,512,1024}; result={}; prices=[]
    for D in range(1,8):
        records,visits=cheap(D,powers,p)
        entry=dict(cutoff=D,representatives_visited=visits,distinct_nonzero_child_cosets=len(records),floors={})
        for n in sorted(pending):
            k=n//16
            savings={}
            for c,price in records.items():
                g=pow(c,k,p)
                savings[g]=savings.get(g,0)+D+1-price
            floor=k*(D+1)-max(savings.values(),default=0)
            entry['floors'][n]=floor
            if floor>mu:
                then=time.monotonic()
                result[n]=verify_winners(n,p,beta,pow(z,1024//n,p),shell,mu,output)
                result[n].update(mixed_floor=floor,cutoff=D,verified_seconds=time.monotonic()-then)
                pending.remove(n)
        prices.append(entry)
        if not pending:break
    rec=dict(prime=p,primitive=z,first_base=seed,beta=beta,child_upper=cap,child_min=mu,child_shell_size=len(shell),
             child_shell=shell,exact_child_nodes=nodes,child_seconds=cs,tables=prices,results=result,
             unresolved=sorted(pending),seconds=time.monotonic()-started)
    assert not pending
    assert (p, z, beta) == (expected['prime'], expected['primitive'], expected['beta'])
    for n, row in result.items():
        for key, reference in expected['results'][str(n)].items():
            assert row[key] == reference, (n, key, row[key], reference)
    (output/'result.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(p,mu,[(n,x['mixed_floor'],x['firsts']) for n,x in result.items()],rec['seconds'],flush=True)

if __name__=='__main__':
    main()
