import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
A=json.loads(Path(__file__).with_name('phase_twins_gram.json').read_text().splitlines()[-1])
n=len(A)

def mul(a,b):
    c=[0]*n
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[(i+j)%n] += u*v*(1 if i+j<n else -1)
    return c
f=[0]*n; f[0]=1; f[1]=-1; f[6]=1
fb=[f[0]]+[-f[n-i] for i in range(1,n)]
ff=mul(f,fb)
target=ff.copy(); target[0]+=97**2
assert mul(A[0],ff)==target
assert all(A[i][j]==(A[0][j-i] if j>=i else -A[0][n+j-i]) for i in range(n) for j in range(n))
assert all(A[i][j]%97==int(i==j) for i in range(n) for j in range(n))
D=[]
L=[[F(int(i==j)) for j in range(n)] for i in range(n)]
for k in range(n):
    delta=A[k][k]-sum(L[k][j]**2*D[j] for j in range(k))
    assert delta>0
    D.append(F(delta))
    for i in range(k+1,n): L[i][k]=(A[i][k]-sum(L[i][j]*L[k][j]*D[j] for j in range(k)))/D[k]
sol={}
x=[0]*n
nodes=0
def visit(k,allow):
    global nodes
    nodes+=1
    if k<0:
        if any(x): sol[tuple(x)]=9412-allow
        return
    center=-sum((L[i][k]*x[i] for i in range(k+1,n)),F(0))
    den=center.denominator
    W=allow/D[k]*den**2
    delta=isqrt(W.numerator//W.denominator)
    bot=-((delta-center.numerator)//den)
    top=(center.numerator+delta)//den
    for v in range(bot,top+1):
        x[k]=v
        visit(k-1,allow-D[k]*(v-center)**2)
    x[k]=0
visit(n-1,F(9412))
first=(1,-1,0,0,0,0,1)+(0,)*9
second=(1,)+(0,)*9+(-1,)+(0,)*4+(1,)
def orb(t):
    o=set()
    for _ in range(32):
        o.add(t); t=(-t[-1],)+t[:-1]
    return o
assert set(sol)==orb(first)|orb(second)
assert len(sol)==64 and set(sol.values())=={9412}
print('Exact rational LDL and integer sqrt enumeration verified:', nodes,'nodes,',len(sol),'nonzero points through 9412, all of energy 9412.')
