"""Frozen constructor. Only original integer G,J enter the compiler."""
def negacyclic(n):
    out=[[0]*n for _ in range(n)]
    for j in range(n-1): out[j+1][j]=1
    out[0][-1]=-1
    return out
def case(m,M,name,perturb=False):
    n=2*m; d=2*n; G=[[0]*d for _ in range(d)]; J=[[0]*d for _ in range(d)]
    S=negacyclic(n)
    for i in range(n):
        G[i][i]=2*M+int(perturb); G[n+i][n+i]=2*M+1
        G[i][n+i]=G[n+i][i]=M
        for j in range(n): J[i][j]=J[n+i][n+j]=S[i][j]
    for j in range(n):
        row=(j+m)%n; sign=1 if j+m<n else -1
        G[row][n+j]-=M*sign; G[n+row][j]+=M*sign
    return {'id':name,'G':G,'J':J}
def build():
    M=2**64
    cases=[case(m,M,f'sparse-triple-tensor-m{m}') for m in (2,4,8)]
    cases.append(case(2,M,'valid-metric-mismatch',True))
    return {'cases':cases}
