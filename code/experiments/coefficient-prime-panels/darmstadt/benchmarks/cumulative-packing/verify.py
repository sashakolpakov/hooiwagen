"""Independent endpoint and all-critical-point proof by normalized incomplete-beta moments."""
import hashlib,json,math,re,sys,time
from pathlib import Path
from flint import arb,ctx,fmpq as R, fmpq_poly as Poly
from functools import lru_cache
D=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
X=Poly([0,1])
def harmonics(n,top):
    lam=n//2-1;result=[]
    for j in range(top+1):
        row=[R(0)]*(j+1);div=math.comb(j+n-3,j)
        for i in range(j//2+1):
            e=j-2*i
            row[e]=R((-1)**i*(2**e)*math.factorial(lam+j-i-1),math.factorial(lam-1)*math.factorial(i)*math.factorial(e)*div)
        a=Poly(row);assert a(1)==1;result.append(a)
    return result
def expand(f,basis):
    ans=[R(0)]*len(basis);r=f
    for j in range(f.degree(),-1,-1):
        ans[j]=r[j]/basis[j][j];r=r-ans[j]*basis[j]
    assert not r;return ans
def polynomial(n,doc,weights):
    k=doc['k'];s=R(doc['s']);h=harmonics(n,2*k+1)
    dim=[math.comb(n+j-1,j)-(math.comb(n+j-3,j-2) if j>=2 else 0) for j in range(k+1)]
    Z=sum((dim[j]*h[j] for j in range(k+1)),Poly())
    # The evaluation kernel at 1, minus its last-harmonic correction, is divisible by X-s.
    g0,rem=divmod(Z-h[k+1]*Z(s)/h[k+1](s),X-s);assert not rem;g=g0/g0(1)
    low=(X-s)*g;f=low*g;orig=expand(f,h);p=expand(g,h);rel=[p[j]/dim[j] for j in range(k+1)]
    other=low
    for w,(i,j) in zip(weights,[(k-1,k),(k-2,k),(k//2,k),(0,k),(k-3,k-1)],strict=True):
        if not w:continue
        q=rel[j]*h[i]-rel[i]*h[j]+(rel[i]-rel[j])*h[k+1];dd=expand(q*g,h)
        assert dd[0]==0 and q(1)==0
        sg=next(v['sign'] for v in doc['arms'] if (v['i'],v['j'])==(i,j))
        step=sg*min(c/(-sg*d) for c,d in zip(orig,dd) if sg*d<0);other+=w*step*q
    combined=other*g;end=expand(combined,h)
    assert min(end)>=0 and end[0]>0 and end[0]==orig[0] and f(1)==combined(1)
    # Separate check of the spherical harmonic constant, via ordinary even moments.
    M=R(1);mean=combined[0]
    for j in range(2,combined.degree()+1,2):
        M*=R(j-1,n+j-2);mean+=M*combined[j]
    assert mean==end[0] and combined(1)/mean==R(doc['harmonic_ratio'])
    return g,other,combined
def normint(n,dec,h,prec):
    # J_j=(1-v)^(j-1) K_j and v=(1+h)/2. Constant positive normalization
    # removes x^(n-1)/(2(n-1)), x=sqrt((1+h)/(1-h)).
    ctx.prec=prec;v=arb((1+h)/2);a=arb(R(n-1,2));d=len(dec)-1
    term=arb(1);upper=term;v1=1-v
    for l in range(40000):
        term*=v*(d-1+l)/(a+1+l);upper+=term
        if term<arb(2)**(-prec+12):break
    else:raise ArithmeticError('hypergeometric tail was not bounded')
    # Each remaining term ratio <=v, since d-1 <= a+1.
    assert d-1<=(n+1)//2 and v<1
    k=upper.union(upper+term*v/v1);val=arb(dec[d])*k
    for j in range(d-1,-1,-1):
        k=(a-(j-1)*v1*k)/(a+1-j);val=val*v1+arb(dec[j])*k
    return val/v1
def signs(n,g,factor,f,H,cert):
    dec=f(Poly([1,-2])).coeffs();boxes=[(R(q[0]),R(q[1])) for q in cert['root_boxes']]
    assert f(-1)<0 and len(boxes)==f.degree() and all(-1<a<b<H for a,b in boxes) and all(b<c for (_,b),(c,_) in zip(boxes,boxes[1:]))
    rec=[];bins=[0,0]
    for i,(a,b) in enumerate(boxes+[(H,H)]):
        if a<b:
            # Distinct sign-changing intervals reaching the full degree prove exhaustivity.
            crossing=[j for j,z in enumerate([g,factor]) if z(a)*z(b)<0];assert len(crossing)==1
            bins[crossing[0]]+=1
            # Bound |f| on the whole recorded interval by the monomial 1-norm
            # of each independently reconstructed factor in its LOCAL variable.
            local=Poly([a,b-a]);upper=math.prod(sum(abs(c) for c in z(local).coeffs()) for z in (g,factor))
        else:upper=R(0)
        for prec in (256,512,1024,2048,4096,8192):
            v=normint(n,dec,a,prec)
            if upper:
                xa2=(1+a)/(1-a);xb2=(1+b)/(1-b)
                drift=arb(2*(n-1)*(b-a)*upper/(xa2*(1-b)**3))*arb(xb2/xa2)**R(n-3,2)
            else:drift=arb(0)
            if v+drift<0:break
        else:raise AssertionError(('integral nonnegative or uncertain',n,i,prec,str(v),str(drift)))
        rec.append(dict(i=i,left=str(a),right=str(b),bits=prec,scaled_upper=str((v+drift).upper())))
    assert bins==[g.degree(),factor.degree()]
    return rec
def bound(n,det,H,Rat):
    ctx.prec=512
    cost=2*(1-arb(H))/arb.pi()*(arb(Rat*math.factorial(n//2)*det)**R(2,n))
    val=int(cost.floor().unique_fmpz())
    assert val<cost<val+1
    return val

def official_digest(n,seed,case):
    # Reproduce the organizer's published power-basis HNF and its footer.
    P=int(case['P'],16)
    root=int(case['root'],16)
    assert P>1 and 0<root<P and pow(root,n,P)==P-1
    out=hashlib.sha256()
    out.update(b'[')
    power=1
    for i in range(n):
        head=P if i==0 else (-power)%P
        tail=bytearray(b' 0'*(n-1))
        if i:tail[2*i-1]=ord('1')
        out.update(b'['+str(head).encode()+tail+b']\n')
        power=power*root%P
    out.update(f']\n{n} {2*n} {seed}\n'.encode())
    out.update(b'[1'+b' 0'*(n-1)+b' 1]\n')
    assert out.hexdigest()==case['original']
    return P

def check(n):
    start=time.process_time()
    doc=read(D/f'certificate-{n}.json')
    H=R(doc['H']);assert -1<H<=R(1,2)
    g,b,f=polynomial(n,doc,list(map(R,doc['weights'])))
    critical=signs(n,g,b,f,H,doc)
    for case in doc['cases']:
        P=official_digest(n,case['seed'],case)
        cap=bound(n,P,H,R(doc['harmonic_ratio']))
        assert cap==case['squared_ceiling']
        print(n,case['seed'],cap,case['original'],flush=True)
    print('critical points',len(critical)-1,'CPU seconds',round(time.process_time()-start,3),flush=True)

if __name__=='__main__':
    for n in (list(map(int,sys.argv[1:])) or [256,512,1024]):
        assert n in (256,512,1024)
        check(n)
