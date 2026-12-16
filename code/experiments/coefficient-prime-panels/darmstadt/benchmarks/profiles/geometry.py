"""Reconstruct every necessary interval and Fourier suffix bound from the original HNF."""
from pathlib import Path
import gzip
import hashlib
import json
import math
import re
from fractions import Fraction as Q
from flint import arb,ctx,fmpz,fmpz_mat as Mat

HERE=Path(__file__).resolve().parent
EXPECTED={128:'3eb868c277a23481ab377022b66f3773ac9e61b143230db5eabeabc5e25e62ff',256:'c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71'}
def root(v,d):
    x=int(fmpz(v).root(d))
    assert x**d<=v<(x+1)**d
    return x
def sqrt_up(v):
    k=math.isqrt(v)
    return k+(k*k<v)
def upperlog(x):
    assert x>=1
    z=(x-1)/(x+1);v=z;s=Q(0)
    for j in range(40):
        s+=v/(2*j+1);v*=z*z
    return 2*(s+v/(81*(1-z*z)))
def radius(d,B,N):
    lo=root(N,d)+1
    assert (lo-1)**d<N
    den=4096
    l,r=den,d*den
    while r-l>1:
        m=(r+l)//2
        if B**d*m*(den*d-m)**(d-1)<N*den**d*(d-1)**(d-1):r=m
        else:l=m
    a=Q(root(N<< (16*d),d),65536);T=Q(r,den);c=(B+lo)//2
    psi=(T-1)**2/(T-1-upperlog(T))
    assert T>1 and psi>0
    R2=int(max(B-c,c-lo)**2+B*B*psi*upperlog(Q(B)/a)/2)
    return a,lo,c,R2
def geometry(n,B):
    f=HERE/f'geometry-{n}-{B}.gz'
    dat=json.loads(gzip.decompress(f.read_bytes()))
    raw=gzip.decompress((HERE/f'hnf-{n}.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==dat['official']==EXPECTED[n]
    lines=raw.splitlines();nums=lambda s:list(map(int,re.findall(rb'-?\d+',s)))
    hnf=[nums(s)for s in lines[:n]]
    assert nums(b' '.join(lines[n:]))==[n,2*n,0,1]+[0]*(n-1)+[1]
    P=hnf[0][0];r=-hnf[1][0]%P;d=n//2
    for i,v in enumerate(hnf):
        assert v[1:]==[int(i==j)for j in range(1,n)] and (not i or (v[0]+pow(r,i,P))%P==0)
    assert pow(r,n,P)==P-1
    # Earlier mathematical class certificates are the cited premises at the two ranks.
    N=P*{128:66049,256:35000001}[n]
    C=Mat(dat['basis'])
    ev=[1]+[(pow(r,i,P)+pow(r,-i,P))%P for i in range(1,d)]
    assert C.nrows()==C.ncols()==d and abs(C.det())==P and all(int(a)%P==0 for a in (C*Mat(d,1,ev)).entries())
    qi=C.inv().transpose()*P
    assert all(x.q==1 for x in qi.entries())
    V=Mat(d,d,[int(x)for x in qi.entries()])
    eye=Mat([[int(i==j)for j in range(d)]for i in range(d)])
    assert C*V.transpose()==eye*P
    data=[list(map(int,s.split()))for s in dat['input'].splitlines()]
    dm,sc,hi,low,guard,nc=data[0]
    assert dm==d and sc>0 and guard>0 and len(data)==4+2*d+nc
    w,off,box=data[1:4];A=Mat(data[4:4+d]);cuts=data[4+d:4+d+nc]
    assert len(w)==len(box)==len(off)==d and min(w)>0 and A.nrows()==A.ncols()==d
    assert all(A[i,i]==sc and all(A[i,j]==0 for j in range(i)) for i in range(d))
    slack=sc*sc*C*C.transpose()-A.transpose()*Mat([[w[j]*int(i==j)for j in range(d)]for i in range(d)])*A
    L,_,perm,rank=slack._fflu()
    assert rank==d and perm==list(range(d)) and all(L[i,i]>0 for i in range(d))
    a,trace_min,c,rad=radius(d,B,N);S=c*V
    AV0=A*S
    h0=[int(AV0[i,0])for i in range(d)]
    assert off==[(u+P//2)//P for u in h0]
    assert box==[(abs(c*int(V[i,0]))+sqrt_up(rad*sum(int(t)**2 for t in z)))//P for i,z in enumerate(V.tolist())]
    assert ((hi<<64)+low)==(sqrt_up(sc*sc*rad)+sqrt_up((sum(w)+3)//4))**2
    ctx.prec=320;F=1<<90;mid=[];err=[]
    for k in range(2*n):
        if k%(n//2)==0:
            mid.append([2*F,0,-2*F,0][k//(n//2)]);err.append(0)
        else:
            b=(arb(k)/n).cos_pi()*F;t=int(b.floor().unique_fmpz())
            mid.append(2*t+1);err.append(1)
    MC=Mat([[mid[((2*i+1)*j)%(2*n)]for i in range(d)]for j in range(d)])
    ER=Mat([[err[((2*i+1)*j)%(2*n)]for i in range(d)]for j in range(d)])
    def dot(z):
        absz=Mat([[abs(int(t))for t in r]for r in z.tolist()])
        return (z*MC).tolist(),(absz*ER).tolist()
    assert nc==len(dat['pivots'])==len(dat['directions']) and dat['K']>0
    Vc=Mat([[0]*i+cs for i,l,h,*cs in cuts])*V;mid,err=dot(Vc);K=dat['K'];fn=[]
    for row,(lo,up),(m1,m2),val,eps in zip(cuts,dat['directions'],dat['pivots'],mid,err):
        i,l,h,*cs=row
        assert 0<=i<d and len(cs)==d-i and cs[0]>0
        assert len(lo)==len(up)==d
        assert all((z-e)*K>=v*2*F*P and (z+e)*K<=u*2*F*P for z,e,v,u in zip(val,eps,lo,up))
        for m,aa,b in ((m1,[-x for x in lo],-l),(m2,up,h)):
            assert m>max(aa) and (m*(B if m>=0 else trace_min)-root(N*math.prod(m-x for x in aa),d))//K==b
        fn.append((lo,up))
    assert all(cuts[i][0]==i and cuts[i][3:]==[1]+[0]*(d-1-i)for i in range(d))
    AV=A*V;col=[int(AV[i,0])for i in range(d)]
    for i in range(d):AV[i,0]=0
    val,err=dot(AV);K0=dat['suffix_scale'];SS=[0]*d;SS0=0
    log=[]
    for i in range(1,65):
        f=Q(i,66);z=f/(2-f)
        upper=2*(sum(z**(2*j+1)/(2*j+1)for j in range(32))+z**65/(65*(1-z*z)))-f
        log.append((f,Q(-(-upper.numerator*2**40//upper.denominator),1<<40)))
    for i in reversed(range(d)):
        M,M0=dat['suffix'][i];den=2*F*P*sc
        for j in range(d):
            v=(K0*(abs(val[i][j])+err[i][j])+den-1)//den
            SS[j]+=w[i]*int(v)**2
        SS0+=w[i]*((abs(col[i])*K0+P*sc-1)//(P*sc))**2
        assert M*M>=max(SS) and M0*M0>=SS0
        m=Q(M,K0)
        t=min((B-a)*m/f+a*up/(2*f*m)for f,up in log)+max(B-c,c-trace_min)*Q(M0,K0)
        z=t*sc+math.isqrt((sum(w[i:])+3)//4)+1
        v0,v1=data[4+d+nc+i];assert (v0<<64)+v1==int(z*z)
    return dat,N,fn[:d]
