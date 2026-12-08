"""Bounded exact rational child search, separate from coefficient acquisition."""
from fractions import Fraction as F
from math import isqrt
import hashlib,json,time
import exact as e
from lll import reduce

class Stop(Exception):pass

def search(g,cap,seconds=5,node_limit=100000,improvement=lambda _:None,identity_basis=False):
    started=time.monotonic();deadline=started+seconds;n=g.nrows();assert n==4
    reduced=(dict(status='fixed_identity_control',transform=e.rows(e.eye(n)),gram=e.rows(g)) if identity_basis
             else reduce(e.rows(g),20000,min(2,seconds)))
    u=e.mat(reduced['transform'])
    assert abs(e.frac(u.det()))==1 and u*g*u.transpose()==e.mat(reduced['gram'])
    h=u*g*u.transpose();mu,piv=e.gs(h)
    i=min(range(n),key=lambda k:(g[k,k],k));best=e.frac(g[i,i]);word=[int(k==i) for k in range(n)]
    for j in range(n):
        v=[int(u[j,k]) for k in range(n)];q=e.energy(g,v)
        if q<best:best=q;word=v
    assert best.denominator==1
    initial=dict(energy=best,word=word[:]);content=e.grid(g);x=[0]*n;nodes=0;leaves=0;improvements=[]
    dig=hashlib.sha256();frontier=None;reason='complete'
    def event(v):dig.update((json.dumps(e.encode(v),separators=(',',':'))+'\n').encode())
    def walk(k,used):
        nonlocal nodes,leaves,best,word,frontier,reason
        if nodes>=node_limit or time.monotonic()>=deadline:
            reason='node_limit' if nodes>=node_limit else 'soft_time_limit'
            frontier=dict(level=k,used=used,suffix=x[k+1:]);raise Stop
        nodes+=1;event(['node',k,used,x[k+1:]])
        bound=min(cap,int(best)-1);bound=bound//content*content
        if used>bound:event(['overcap']);return
        if k<0:
            leaves+=1
            if any(x):
                z=e.mat([[v] for v in x]);v=[int(t) for t in e.col(u.transpose()*z,0)];q=e.energy(g,v)
                assert q==used and q>0
                if q<best:
                    best=q;word=v;record=dict(node=nodes,energy=q,word=v,reduced_word=x[:]);improvements.append(record)
                    event(['improve',record]);improvement(record)
            return
        center=sum(mu[j][k]*x[j] for j in range(k+1,n));r=(F(bound)-used)/piv[k]
        if r<0:return
        b=center.denominator;a=center.numerator;t=r*b*b;m=isqrt(t.numerator//t.denominator)
        lo=-((a+m)//b);hi=(-a+m)//b
        assert lo== -((a+m)//b)
        event(['interval',lo,hi,center,r])
        for z in range(lo,hi+1):
            x[k]=z;walk(k-1,used+piv[k]*(z+center)**2)
        x[k]=0
    try:walk(n-1,F(0))
    except Stop:pass
    # This helper also accepts ordinary Grams; an orbit determinant bound
    # requires a marking and belongs to the separately validated caller.
    lower=content
    if reason=='complete':lower=max(lower,min(int(best),(cap//content+1)*content))
    return dict(status=reason,cap=cap,node_limit=node_limit,seconds_limit=seconds,identity_basis=identity_basis,lll=reduced,
                reduced_gram=e.rows(h),mu=mu,pivots=piv,initial=initial,energy=best,word=word,
                lower=lower,nodes=nodes,leaves=leaves,improvements=improvements,
                frontier=frontier,tree_sha256=dig.hexdigest(),seconds=time.monotonic()-started)
