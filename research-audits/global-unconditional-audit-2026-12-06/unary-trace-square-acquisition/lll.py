"""Exact Gram-LLL with an auditable unimodular partial basis.

Credited antecedent: local-before-norm-acquisition/lll.py. This isolated
copy adds a soft time limit and event digest; no old experiment is imported.
"""
from fractions import Fraction as F
import hashlib,json,time
from exact import gs,bits

def reduce(gram,limit=20000,seconds=10):
    started=time.monotonic();deadline=started+seconds;n=len(gram)
    g=[[F(x) for x in row] for row in gram];u=[[int(i==j) for j in range(n)] for i in range(n)]
    work=dict(iterations=0,swaps=0,size_reductions=0,gs_recomputations=0,max_gram_bits=0,max_transform_bits=1)
    digest=hashlib.sha256();events=[]
    def event(x):
        digest.update((json.dumps(x,separators=(',',':'))+'\n').encode());events.append(x)
    def update():
        work['gs_recomputations']+=1;work['max_gram_bits']=max(work['max_gram_bits'],bits(g));work['max_transform_bits']=max(work['max_transform_bits'],bits(u))
        return gs(g)
    mu,d=update();k=1;reason='complete'
    while k<n:
        if work['iterations']>=limit:reason='iteration_limit';break
        if time.monotonic()>=deadline:reason='soft_time_limit';break
        work['iterations']+=1
        for j in range(k-1,-1,-1):
            t=mu[k][j]+F(1,2);q=t.numerator//t.denominator
            if q:
                old=g[k][:];diagonal=g[k][k]-2*q*g[k][j]+q*q*g[j][j]
                for i in range(n):
                    if i!=k:g[k][i]=g[i][k]=old[i]-q*g[j][i]
                g[k][k]=diagonal;u[k]=[x-q*y for x,y in zip(u[k],u[j])]
                work['size_reductions']+=1;event(['reduce',k,j,q]);mu,d=update()
        if d[k]>=(F(3,4)-mu[k][k-1]**2)*d[k-1]:event(['advance',k]);k+=1
        else:
            g[k],g[k-1]=g[k-1],g[k]
            for row in g:row[k],row[k-1]=row[k-1],row[k]
            u[k],u[k-1]=u[k-1],u[k];work['swaps']+=1;event(['swap',k]);mu,d=update();k=max(1,k-1)
    return dict(status=reason,transform=u,gram=g,mu=mu,pivots=d,counts=work,
                iterations_limit=limit,soft_seconds=seconds,stopped_k=k,events=events,
                event_sha256=digest.hexdigest(),seconds=time.monotonic()-started)
