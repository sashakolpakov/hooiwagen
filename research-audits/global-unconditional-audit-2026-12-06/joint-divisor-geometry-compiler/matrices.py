"""Small exact integer/rational matrices, with explicit positive pivots."""
from fractions import Fraction as Q
def eye(n): return [[int(i==j) for j in range(n)] for i in range(n)]
def transpose(a): return [list(x) for x in zip(*a)]
def mul(a,b):
    bt=transpose(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in a]
def neg(a): return [[-x for x in row] for row in a]
def power(a,k):
    out=eye(len(a))
    while k:
        if k&1: out=mul(out,a)
        k//=2
        if k: a=mul(a,a)
    return out
def shift(n):
    a=[[0]*n for _ in range(n)]
    for j in range(n-1): a[j+1][j]=1
    a[0][n-1]=-1
    return a
def blockdiag(a,b):
    return [row+[0]*len(b) for row in a]+[[0]*len(a)+row for row in b]
def combine(a,b,T): return [[int(a)*(i==j)+int(b)*T[i][j] for j in range(len(T))] for i in range(len(T))]
def gram(G,B): return mul(transpose(B),mul(G,B))
def energy(G,x): return sum(a*b for a,b in zip(x,[sum(c*d for c,d in zip(row,x)) for row in G]))
def determinant(a):
    a=[row[:] for row in a]; previous=1; sign=1
    for k in range(len(a)-1):
        p=next((j for j in range(k,len(a)) if a[j][k]),None)
        if p is None: return 0
        if p!=k: a[k],a[p]=a[p],a[k]; sign=-sign
        v=a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                numerator=a[i][j]*v-a[i][k]*a[k][j]
                assert numerator%previous==0
                a[i][j]=numerator//previous
            a[i][k]=0
        previous=v
    return sign*a[-1][-1]
def positive_pivots(a):
    a=[[Q(x) for x in row] for row in a]; piv=[]
    for k in range(len(a)):
        p=a[k][k]; assert p>0; piv.append(p)
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                a[i][j]-=a[i][k]*a[k][j]/p; a[j][i]=a[i][j]
    return piv
