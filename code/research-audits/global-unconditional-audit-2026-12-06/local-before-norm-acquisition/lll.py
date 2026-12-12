"""Standalone exact Gram-LLL adapted from the credited earlier arithmetic core.

No historical code is imported. A stopped output still has a valid
unimodular row transform; only a completed output claims reducedness.
"""
from fractions import Fraction as F
def gs(g):
    n=len(g);mu=[[F(0)]*n for _ in range(n)];d=[]
    for i in range(n):
        for j in range(i):mu[i][j]=(g[i][j]-sum(mu[i][k]*mu[j][k]*d[k] for k in range(j)))/d[j]
        d.append(g[i][i]-sum(mu[i][k]**2*d[k] for k in range(i)));assert d[-1]>0
    return mu,d
def reduce(gram,limit=20000):
    n=len(gram);g=[[F(x) for x in row] for row in gram]
    u=[[int(i==j) for j in range(n)] for i in range(n)]
    counts=dict(iterations=0,swaps=0,size_reductions=0,gs_recomputations=0,max_gram_rational_bits=0,max_transform_bits=1)
    def update():
        counts['gs_recomputations']+=1
        counts['max_gram_rational_bits']=max(counts['max_gram_rational_bits'],*(max(abs(x.numerator).bit_length(),x.denominator.bit_length()) for row in g for x in row))
        counts['max_transform_bits']=max(counts['max_transform_bits'],*(abs(x).bit_length() for row in u for x in row))
        return gs(g)
    mu,d=update();k=1
    while k<n:
        if counts['iterations']>=limit:break
        counts['iterations']+=1
        for j in range(k-1,-1,-1):
            v=mu[k][j]+F(1,2);q=v.numerator//v.denominator
            if q:
                old=g[k][:];diagonal=g[k][k]-2*q*g[k][j]+q*q*g[j][j]
                for i in range(n):
                    if i!=k:g[k][i]=g[i][k]=old[i]-q*g[j][i]
                g[k][k]=diagonal;u[k]=[a-q*b for a,b in zip(u[k],u[j])]
                counts['size_reductions']+=1;mu,d=update()
        if d[k]>=(F(3,4)-mu[k][k-1]**2)*d[k-1]:k+=1
        else:
            g[k],g[k-1]=g[k-1],g[k]
            for row in g:row[k],row[k-1]=row[k-1],row[k]
            u[k],u[k-1]=u[k-1],u[k]
            counts['swaps']+=1;mu,d=update();k=max(1,k-1)
    return dict(status='complete' if k==n else 'incomplete_step_budget',transform=u,gram=g,mu=mu,pivots=d,counts=counts)
