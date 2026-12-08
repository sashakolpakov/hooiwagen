"""One frozen degree-eight Schur DP check. Exact arithmetic. Solver receives G,J only."""
from fractions import Fraction
from itertools import product
from math import isqrt
from sympy import Matrix, eye, zeros

def input_pair():
    n=8
    rot=zeros(n)
    for j in range(n-1):
        rot[j+1,j]=1
    rot[0,n-1]=-1
    native=(2*n**3-1)*eye(n)-n**3*(rot+rot.T)
    basis=eye(n)
    for a,b,t in [(0,3,2),(2,1,-3),(5,0,1),(7,4,2),(1,7,-1),(4,2,2),
                  (3,6,-2),(6,5,1),(0,7,1),(2,5,-2),(4,1,1),(3,0,1)]:
        basis[:,a]=basis[:,a]+t*basis[:,b]
    return basis.T*native*basis,basis.inv()*rot*basis,basis,native

def cube_axis(H):
    # Exact LDL depth-first search through squared norm one, in written coordinates.
    n=H.rows
    lower,diagonal=H.LDLdecomposition()
    x=[0]*n
    def rec(i,cost):
        if i < 0:
            return x.copy() if cost==1 else None
        center=-sum(Fraction(lower[j,i])*x[j] for j in range(i+1,n))
        radius=(1-cost)/Fraction(diagonal[i,i])
        delta=isqrt(radius.numerator//radius.denominator)+1
        middle=center.numerator//center.denominator
        for a in range(middle-delta,middle+delta+2):
            p=cost+Fraction(diagonal[i,i])*(a-center)**2
            if p<=1:
                x[i]=a
                r=rec(i-1,p)
                if r is not None:
                    return r
        return None
    return Matrix(rec(n-1,Fraction(0)))

def solve(G,J):
    n=G.rows
    response=(2*n**3-1)*eye(n)-n**3*(J+J.inv())
    H=G*response.inv()
    assert H==H.T
    axis=cube_axis(H)
    Z=Matrix.hstack(*[J**i*axis for i in range(n)])
    assert abs(Z.det())==1 and Z.T*H*Z==eye(n)
    Q=Z.T*G*Z
    c=min(Q.diagonal())
    inv=Q.inv()
    alph=[isqrt(int(c*inv[i,i])) for i in range(n)]
    # signal, nonzero flag -> least exclusive prefix cost, multiplicity, one prefix
    dp={((0,)*n,False):(0,1,())}
    widths=[1]
    transitions=0
    for i in range(n):
        R=Q[i+1:,i+1:].inv() if i+1<n else zeros(0)
        R=[[Fraction(a) for a in R.row(j)] for j in range(R.rows)]
        col=[int(Q[j,i]) for j in range(i+1,n)]
        nxt={}
        for (u,flag),(E,mult,pre) in dp.items():
            for v in range(-alph[i],alph[i]+1):
                transitions+=1
                F=E+2*u[0]*v+int(Q[i,i])*v*v
                w=tuple(a+t*v for a,t in zip(u[1:],col))
                if F-sum(a*b*r for a,row in zip(w,R) for b,r in zip(w,row) if a and b)>c:
                    continue
                key=(w,flag or v!=0)
                if key not in nxt or F<nxt[key][0]:
                    nxt[key]=(F,mult,pre+(v,))
                elif F==nxt[key][0]:
                    old=nxt[key]
                    nxt[key]=(F,old[1]+mult,old[2])
        dp=nxt
        widths.append(len(dp))
    value,count,word=dp[((),True)]
    witness=Z*Matrix(word)
    assert (witness.T*G*witness)[0]==value
    return value,count,witness,widths,transitions,alph

G,J,T,native=input_pair()
value,count,z,widths,trials,alpha=solve(G,J)
n=G.rows
inc=min(native.diagonal())
bound=isqrt(int(inc*native.inv()[0,0]))
# Separate native brute-force reference; all coordinate bounds equal by rotation.
best=int(inc)
hits=[]
for x in product(range(-bound,bound+1),repeat=n):
    cost=n**3*((x[0]+x[-1])**2+sum((x[i]-x[i-1])**2 for i in range(1,n)))-sum(a*a for a in x)
    if cost<=0 or cost>best: continue
    if cost<best: best,hits=cost,[]
    hits.append(x)
assert tuple(T*z) in hits and best==value==2*n**3-(n-1) and count==len(hits)==2*n
assert all(sum(a!=0 for a in x)==n-1 for x in hits)
print("n",n,"written basis cap",max(abs(t) for t in T),"source-only inputs G,J")
print("local digit radii",alpha,"DP widths",widths,"tested transitions",trials)
print("pure incumbent",inc,"exact minimum",value,"signed minima",count,"support",n-1)
print("independent native cube radius",bound,"words scanned",(2*bound+1)**n)
