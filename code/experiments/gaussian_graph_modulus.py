"""Factor-free Gaussian content of aligned pairs in a negacyclic graph.

Python 3 plus PARI/GP for the independent full original-Gram SVP comparison.
"""
from math import gcd, isqrt
from subprocess import run


def shift(x,j):
    n=len(x)
    out=[0]*n
    for k,a in enumerate(x):
        q,r=divmod(k+j,n)
        out[r]=(-1 if q%2 else 1)*a
    return out


def gauss_div(z,b):
    x,y=z
    u,v=b
    d=u*u+v*v
    return x*u+y*v,y*u-x*v,d


def gauss_gcd(z,b):
    while b!=(0,0):
        x,y,d=gauss_div(z,b)
        u,v=(2*x+d)//(2*d),(2*y+d)//(2*d)
        z,b=b,(z[0]-u*b[0]+v*b[1],z[1]-u*b[1]-v*b[0])
    if z==(0,0):
        return z
    while z[0]<=0 or z[1]<0:
        z=-z[1],z[0]
    return z


def contents(cols,n):
    for j in range(n):
        z=(0,0)
        for col in cols:
            for x,y in zip(col[:n],shift(col[n:],-j)):
                z=gauss_gcd(z,(x,y))
        yield z[0]**2+z[1]**2,j,z


def peel(cols,n,j,b):
    new=[]
    for col in cols:
        xs=[];ys=[]
        for x,y in zip(col[:n],shift(col[n:],-j)):
            v,w,d=gauss_div((x,y),b)
            assert v%d==w%d==0
            xs.append(v//d); ys.append(w//d)
        new.append(xs+shift(ys,j))
    return new


def unpeel(col,n,j,b):
    xs=[];ys=[]
    for x,y in zip(col[:n],shift(col[n:],-j)):
        xs.append(b[0]*x-b[1]*y);ys.append(b[1]*x+b[0]*y)
    return xs+shift(ys,j)


def crt(spec):
    a=0;m=1
    for mod,v in spec:
        assert gcd(mod,m)==1
        a+=m*((v-a)*pow(m,-1,mod)%mod)
        m*=mod
    return a%m


def graph(colslope,m):
    n=len(colslope)
    return [[int(i==j) for i in range(n)]+shift(colslope,j) for j in range(n)]+[
        [0]*n+[m*int(i==j) for i in range(n)] for j in range(n)]


def fits(v,f,m):
    n=len(f)
    cols=[shift(f,j) for j in range(n)]
    return all((v[n+i]-sum(v[j]*cols[j][i] for j in range(n)))%m==0 for i in range(n))


def ball(n,B):
    if n==0:
        yield []
        return
    for i in range(-isqrt(B),isqrt(B)+1):
        for rest in ball(n-1,B-i*i):
            yield [i]+rest


def rank_check(f0):
    n=len(f0);Q=2
    b=2**n; d2=b*b+1; a=Q*d2; d1=a*a+1
    modulus=Q*d1*d2
    mono=[1]+[0]*(n-1)
    # Modulo d1 the slope is -a; at d2 it is -b*zeta^-1.
    # Modulo Q the two swapping factors compose to diag(-zeta,-zeta^-1).
    f=[crt([(d1,-a*mono[i]),(d2,-b*shift(mono,-1)[i]),(Q,shift(f0,-2)[i])])
       for i in range(n)]
    cols=graph(f,modulus)
    current=cols; hist=[]
    while True:
        d,j,beta=max(contents(current,n))
        if d==1: break
        hist.append((d,j,beta))
        current=peel(current,n,j,beta)
    assert [(d,j) for d,j,_ in hist]==[(d1,0),(d2,1)]
    assert all(fits(v,f0,Q) for v in current)
    # Both residual lattices have index 2^n, so inclusion is equality.
    assert modulus//(d1*d2)==Q
    good=[]
    for v in ball(2*n,Q*Q):
        if any(v) and fits(v,f0,Q):
            z=v
            for _,j,beta in reversed(hist):
                z=unpeel(z,n,j,beta)
            assert fits(z,f,modulus)
            assert sum(x*x for x in z)==d1*d2*sum(x*x for x in v)
            good.append(sum(x*x for x in z))
    mu=min(good)
    ties=good.count(mu)
    # Full physical Gram, independent of the discovered Gaussian factors.
    gram=[[sum(a*b for a,b in zip(v,w)) for w in cols] for v in cols]
    raw="["+";".join(",".join(map(str,row)) for row in gram)+"]"
    gp=("g="+raw+";z=qflllgram(g);h=z~*g*z;"
        "s=qfminim(h);print(s[2],\",\",s[1]);quit;\n")
    proc=run(["gp","-q","-f"],input=gp,text=True,capture_output=True,check=True)
    assert proc.stdout.strip()==f"{mu},{ties}",proc
    print(f"F2={f0} m={modulus} peeled={[(j,d) for d,j,_ in hist]} residual=2 "
          f"unscaled min={mu} residual min={mu//(d1*d2)} signed ties={ties}")


if __name__=='__main__':
    rank_check([1,1,1,0])
    rank_check([1,1,0,0])
