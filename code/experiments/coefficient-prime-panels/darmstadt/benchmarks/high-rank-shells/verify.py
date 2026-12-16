"""Rebuild the official HNF bytes and certify the full first shell of four finite enlargements."""
import argparse
import gzip
import hashlib
import json
import math
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from flint import fmpz_mat as Matrix, fmpz_poly as Polynomial
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
SCALE = 1 << 112

def digest(data):
    return hashlib.sha256(data).hexdigest()

def grade(v):
    return sum(int(x)**2 for x in v)

def centered(x, d):
    return (x + d//2) % d - d//2

def official(n, seed, modulus, root):
    """Reconstruct the exact organizer wire hash as a stream."""
    hasher = hashlib.sha256()
    hasher.update(b'[')
    v = 1
    for i in range(n):
        diag = ['0'] * (n-1)
        if i:
            diag[i-1] = '1'
        leading = modulus if i == 0 else -v % modulus
        hasher.update(('[' + str(leading) + ' ' + ' '.join(diag) + ']\n').encode())
        v = v*root % modulus
    assert v == modulus-1
    hasher.update((']\n' + f'{n} {2*n} {seed}\n' + '[1 ' + '0 '*(n-1) + '1]\n').encode())
    return hasher.hexdigest()

def cosine_bounds(n):
    """Integer interval enclosure of cos(j*pi/n), using square roots and addition."""
    S = SCALE
    lo, hi = 0, 0                 # cos(pi/2)
    m = 2
    while m < n:
        lo = math.isqrt((S+lo)*S//2)
        hi = math.isqrt(((S+hi)*S+1)//2)+1
        m *= 2
    assert 0 < lo <= hi < S
    sl = math.isqrt(S*S-hi*hi)
    su = math.isqrt(S*S-lo*lo)+1
    def mul(a,b,c,d):
        vals = (a*c,a*d,b*c,b*d)
        return min(vals)//S, -(-max(vals)//S)
    re = (S,S)
    im = (0,0)
    table = []
    for j in range(2*n):
        table.append(re)
        ac, bs = mul(*re,lo,hi), mul(*im,sl,su)
        ass, bc = mul(*re,sl,su), mul(*im,lo,hi)
        re,im = (ac[0]-bs[1],ac[1]-bs[0]), (ass[0]+bc[0],ass[1]+bc[1])
    assert table[n][0] <= -S <= table[n][1]
    return table

def field_floor(f,n,cs):
    terms=[(i,int(f[i])) for i in range(n) if f[i]]
    return min(sum(v*cs[(j*i)%(2*n)][v<0] for i,v in terms)//SCALE for j in range(1,n,2))

def iroot(x,n):
    a,b = 0,1<<((x.bit_length()+n-1)//n)
    while b>a+1:
        c=(a+b)//2
        if c**n<=x:a=c
        else:b=c
    return b if b**n<=x else a

def orbit(v):
    w=tuple(v);out=set()
    while w not in out:
        out.add(w)
        w=(-w[-1],)+w[:-1]
    return out

def validate(inp, solver, timeout):
    start=time.process_time()
    n,s=inp['n'],inp['seed']
    P,r=int(inp['P'],16),int(inp['r'],16)
    assert official(n,s,P,r)==inp['official']
    y=inp['word'];Y=Polynomial(y);f=Polynomial([1]+[0]*(n-1)+[1])
    star=lambda x:Polynomial([int(x[0])]+[-int(x[n-i]) for i in range(1,n)])
    p,site,k=inp['p'],inp['site'],inp['k'];q=inp['q'];m=p*2**k;D=2*p
    assert grade(y)==q and 0<q and m==inp['enlargement']
    assert abs(int(Y.resultant(f)))==P*m*int(inp['remaining'],16) and int(inp['remaining'],16)>1
    powers=[pow(r,j,P) for j in range(n)]
    def original(w):
        return sum(a*b for a,b in zip(w,powers))%P==0
    assert original(y)
    if p>1:
        assert math.gcd(p,P)==1 and all(p%v for v in range(2,math.isqrt(p)+1))
        assert pow(site,n,p)==p-1 and sum(a*pow(site,i,p)for i,a in enumerate(y))%p==0
    odd=[pow(site,-i,p)if p>1 else 0 for i in range(n)]
    def label(a,b):
        return [centered(2*a*x+p*((b>>(j%k))&1 if k else 0),D) for j,x in enumerate(odd)]
    def step(a,b):
        return a*site%p, ((b>>1)|((b&1)<<1)) if k==2 else b
    for a,b in ([(1,0)]if p>1 else [])+[(0,1<<j)for j in range(k)]:
        w=label(a,b);v=Polynomial(w)*Y%f
        assert all(z%D==0 for z in v) and original([int(v[i]//D)for i in range(n)])
        rot=[-w[-1],*w[:-1]]
        assert [centered(z,D)for z in rot]==label(*step(a,b))
    seen=set();representatives=[]
    for a in range(p):
        for b in range(1<<k):
            pt=(a,b)
            if pt in seen:continue
            if a or b:representatives.append(pt)
            while pt not in seen:
                seen.add(pt);pt=step(*pt)
            assert pt==(a,b)
    assert len(seen)==m
    # Mod 2 reads the dyadic phases. Mod p at coordinate zero reads the odd scalar.
    assert p%2==1 and k<=2 and k<=n
    cs=cosine_bounds(n);gram=Y*star(Y)%f
    def gram_residual(bank):
        ops=[];H=gram
        for terms,mass in bank:
            assert mass>=0
            v=[0]*n
            for j,c in terms:v[j]+=c
            g=Polynomial(v)
            ops.append((g,star(g),mass));H-=mass*(g*star(g)%f)
        assert H==star(H) and field_floor(H,n,cs)>0
        return H,ops
    if 'banks' in inp:
        floors=[0]*len(representatives)
        for bank in inp['banks']:
            H,ops=gram_residual(bank)
            # Use the full integer resultant directly, independently of the producer norm tower.
            norm=int(H.resultant(f));assert norm>0
            reserve=iroot(norm//m**2,n);assert reserve**n*m*m<=norm<(reserve+1)**n*m*m
            for i,(a,b) in enumerate(representatives):
                c=Polynomial(label(a,b));raw=0
                for g,_,mass in ops:
                    u=g*c%f
                    raw+=mass*sum(centered(int(u[j]),D)**2 for j in range(n))
                floors[i]=max(floors[i],raw//(D*D)+reserve)
    else:
        cert=inp['secant'];raw=(HERE/'seed-one-slopes.gz').read_bytes();assert digest(raw)==cert['sha']
        K=cert['denominator'];H,ops=gram_residual(cert['weights'])
        slopes=np.frombuffer(gzip.decompress(raw),dtype=np.int8).reshape(len(representatives),len(ops),n)
        # Euclidean rational-polynomial inversion provides a separate remaining-square check.
        from flint import fmpq_poly
        unit,inv,_=fmpq_poly(H).xgcd(fmpq_poly(f))
        assert unit==1
        degree_den=int(inv.denom());adj=inv.numer();assert H*adj%f==degree_den and adj==star(adj)
        floors=[]
        for block,(a,b) in zip(slopes,representatives):
            assert not b
            c=Polynomial(label(a,b));grad=Polynomial([0]);bonus=0
            for sl,(g,ft,mass) in zip(block,ops):
                srow=list(map(int,sl));u=g*c%f;grad+=mass*(ft*Polynomial(srow)%f)
                for i in range(n):
                    v=int(u[i])%D;t=v+D*((srow[i]*D-2*K*v+K*D)//(2*K*D))
                    val=K*t*t-srow[i]*D*t
                    assert val<=K*(t-D)**2-srow[i]*D*(t-D) and val<=K*(t+D)**2-srow[i]*D*(t+D)
                    bonus+=mass*val
            A=grad*star(grad)%f;penalty=sum(int(adj[j])*int(A[j])for j in range(n))
            assert penalty>=0
            num=4*K*degree_den*bonus-D*D*penalty
            floors.append(-(-num//(4*K*K*D*D*degree_den)))
        assert min(floors)==cert['expected_lower']
    assert min(floors)>q
    result=dict(n=n,seed=s,official=inp['official'],q=q,index=m,remaining=inp['remaining'],affine_reps=len(representatives),affine_labels=m-1,min_verified_affine_floor=min(floors))
    if solver:
        steps=range(n)
        if inp['bitreverse']:
            width=n.bit_length()-1;steps=[int(format(i,'0'+str(width)+'b')[::-1],2)for i in steps]
        order=[inp['stride']*i%n for i in steps];assert len(set(order))==n
        G=Matrix([[4*int(gram[(j-i)%n])*(1 if j>=i else -1)for j in order]for i in order])
        chol=np.linalg.cholesky(np.array(G.tolist(),float))
        exp=math.floor(math.log2((1<<(24 if (n,s)==(512,0)else 29))/np.max(chol)))
        scale,den=1<<max(exp,0),1<<max(-exp,0)
        T=np.rint(.99*(scale/den)*chol).astype(np.int64);tt=Matrix(T.tolist())
        error=99**2*scale**2*G-100**2*den**2*(tt*tt.transpose())
        lam=field_floor(gram,n,cs);assert lam>0
        assert max(sum(abs(int(v))for v in row) for row in error.tolist()) < (100**2-99**2)*scale**2*4*lam
        maxz=math.isqrt(q//lam);cap=4*q*scale**2//den**2
        txt=[' '.join(map(str,T.flat))]+[f'{i} {cap} '+'0 '*n for i in range(1,maxz+1)]
        with tempfile.NamedTemporaryFile() as out:
            proc=subprocess.run([solver,str(n),'pin','2000000000',str(timeout),out.name],input=('\n'.join(txt)+'\n').encode(),capture_output=True,check=True)
            stats=[s.split()for s in proc.stdout.decode().splitlines()]
            assert [int(i[0])for i in stats]==list(range(1,maxz+1)) and all(int(row[3])==0 for row in stats)
            shell=set()
            for ln in Path(out.name).read_text().splitlines():
                request,*entries=map(int,ln.split());a=[0]*n
                for i,v in zip(entries[::2],entries[1::2]):a[order[i]]=v
                assert a[order[-1]]==max(map(abs,a))==request
                polynomial=Polynomial(a)*Y%f;v=[int(polynomial[j])for j in range(n)]
                if 0<grade(v)<=q:
                    assert original(v);shell.update(orbit(v))
            assert shell==orbit(y) and len(shell)==2*n
            assert digest(json.dumps(sorted(shell),separators=(',',':')).encode())==inp['signed_sha']
            result.update(signed_firsts=len(shell),nodes=sum(int(row[1])for row in stats),solver_cpu=float(stats[-1][5]))
    result['driver_cpu']=time.process_time()-start
    return result

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rank',type=int);ap.add_argument('--seed',type=int)
    ap.add_argument('--affine-only',action='store_true');ap.add_argument('--solver-cpu',type=int,default=240)
    args=ap.parse_args()
    cases=[v for v in json.loads((HERE/'inputs.json').read_bytes()) if args.rank in (None,v['n']) and args.seed in (None,v['seed'])]
    assert cases
    with tempfile.TemporaryDirectory() as td,threadpool_limits(1):
        exe=None
        if not args.affine_only:
            exe=str(Path(td)/'sparse-tree');subprocess.run(['c++','-std=c++17','-O3',str(HERE/'sparse_tree.cpp'),'-o',exe],check=True)
        for case in cases:print(json.dumps(validate(case,exe,args.solver_cpu)),flush=True)
if __name__=='__main__':main()
