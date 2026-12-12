"""Exact binary Gaussian Hermitian SVP, with input-only marked Z^4 recovery.

Convention: q(z)=conj(z)^T H z, H[0,1]=c. No floating-point arithmetic.
The completion certificate is a rational Schur bound and at most 52 candidates.
"""
from fractions import Fraction as F
from math import gcd, lcm
import time
import sys

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

ZERO = (F(0), F(0))
ONE = (F(1), F(0))
J0 = [[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]

def ca(a,b): return (a[0]+b[0], a[1]+b[1])
def cn(a): return (-a[0],-a[1])
def cs(a,b): return ca(a,cn(b))
def cc(a): return (a[0],-a[1])
def cm(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def norm(a): return a[0]*a[0]+a[1]*a[1]
def cd(a,b):
    v=cm(a,cc(b)); d=norm(b)
    return (F(v[0])/d,F(v[1])/d)
def ci(a):
    assert all(F(x).denominator==1 for x in a)
    return tuple(int(x) for x in a)
def enc(x):
    if isinstance(x,F): return str(x)
    if isinstance(x,(tuple,list)): return [enc(v) for v in x]
    if isinstance(x,dict): return {k:enc(v) for k,v in x.items()}
    return x
def transpose(a): return [list(x) for x in zip(*a)]
def mm(a,b): return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]
def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def inverse_det(a):
    n=len(a); w=[list(map(F,a[i]))+eye(n)[i] for i in range(n)]; det=F(1)
    for j in range(n):
        p=next((i for i in range(j,n) if w[i][j]),None)
        if p is None: raise ValueError("singular matrix")
        if p!=j: w[j],w[p]=w[p],w[j]; det=-det
        t=w[j][j]; det*=t; w[j]=[x/t for x in w[j]]
        for i in range(n):
            if i!=j:
                t=w[i][j]; w[i]=[x-t*y for x,y in zip(w[i],w[j])]
    return [r[n:] for r in w],det
def positive(a):
    n=len(a)
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(n)): raise ValueError("Gram is not symmetric")
    w=[r[:] for r in a]
    for i in range(n):
        if w[i][i]<=0: raise ValueError("Gram is not positive definite")
        for j in range(i+1,n):
            for k in range(i+1,n): w[j][k]-=w[j][i]*w[i][k]/w[i][i]
def realify(h):
    a,b,c=h; r,s=c
    return [[a,F(0),r,-s],[F(0),a,s,r],[r,s,b,F(0)],[-s,r,F(0),b]]
def qvalue(g,v): return sum(v[i]*g[i][j]*v[j] for i in range(4) for j in range(4))
def matvec(a,v): return [sum(x*y for x,y in zip(r,v)) for r in a]
def henergy(h,z):
    a,b,c=h
    return a*norm(z[0])+b*norm(z[1])+2*cm(cm(cc(z[0]),c),z[1])[0]
def nearest(x):
    x=F(x); return (2*x.numerator+x.denominator)//(2*x.denominator)
def nearest_all(x):
    x=F(x); a=x.numerator//x.denominator; t=x-a
    return [a] if t<F(1,2) else [a+1] if t>F(1,2) else [a,a+1]
def nearc(z): return (nearest(z[0]),nearest(z[1]))

class Budget(Exception): pass
class Work:
    def __init__(self,limit):
        self.limit=limit; self.total=0; self.counts={}; self.max_numerator_bits=0; self.max_denominator_bits=0
    def charge(self,name,n=1):
        self.total+=n; self.counts[name]=self.counts.get(name,0)+n
        if self.total>self.limit: raise Budget(name)
    def see(self,x):
        if isinstance(x,(tuple,list)):
            for v in x:self.see(v)
        elif isinstance(x,(int,F)):
            t=F(x); self.max_numerator_bits=max(self.max_numerator_bits,abs(t.numerator).bit_length()); self.max_denominator_bits=max(self.max_denominator_bits,t.denominator.bit_length())
    def record(self): return dict(total_charged=self.total,counts=self.counts,max_observed_numerator_bits=self.max_numerator_bits,max_observed_denominator_bits=self.max_denominator_bits)

def gxgcd(a,b,w):
    old,r=a,b; u,v=ONE,ZERO; s,t=ZERO,ONE; steps=[]
    while r!=ZERO:
        w.charge("gaussian_divisions")
        q=nearc(cd(old,r)); rem=cs(old,cm(q,r))
        assert 2*norm(rem)<=norm(r)
        steps.append(dict(a=old,b=r,q=q,remainder=rem))
        old,r=r,rem; u,s=s,cs(u,cm(q,s)); v,t=t,cs(v,cm(q,t)); w.see([old,r,u,v,s,t,q])
    assert ca(cm(u,a),cm(v,b))==old
    return old,u,v,steps

def recover(g,j,w):
    e=eye(4); u=e[0]; ju=matvec(j,u)
    for k in range(1,4):
        w.charge("chart_trials")
        c=transpose([u,ju,e[k],matvec(j,e[k])])
        try: inv,det=inverse_det(c); partner=k; break
        except ValueError: pass
    else: raise ValueError("no rational Gaussian orbit chart")
    d=lcm(*(x.denominator for row in inv for x in row))
    columns=[[(d*inv[0][i],d*inv[1][i]),(d*inv[2][i],d*inv[3][i])] for i in range(4)]
    vectors=[list(map(int,row)) for row in e]; operations=[]
    w.see([inv,d,columns])
    def action(z,v):
        z=ci(z); jv=matvec(j,v)
        return [z[0]*a+z[1]*b for a,b in zip(v,jv)]
    def swap(p,k):
        if p==k:return
        w.charge("module_column_swaps"); columns[p],columns[k]=columns[k],columns[p];vectors[p],vectors[k]=vectors[k],vectors[p]
        operations.append(dict(kind="swap",p=p,k=k))
    def combine(p,k,row):
        a,b=columns[p][row],columns[k][row]
        if b==ZERO:return
        h,u,v,steps=gxgcd(a,b,w); s=cn(cd(b,h));t=cd(a,h)
        for z in (u,v,s,t):ci(z)
        w.charge("module_column_combinations")
        cp,ck=columns[p],columns[k];vp,vk=vectors[p],vectors[k]
        columns[p]=[ca(cm(u,x),cm(v,y)) for x,y in zip(cp,ck)]
        columns[k]=[ca(cm(s,x),cm(t,y)) for x,y in zip(cp,ck)]
        vectors[p]=[x+y for x,y in zip(action(u,vp),action(v,vk))]
        vectors[k]=[x+y for x,y in zip(action(s,vp),action(t,vk))]
        operations.append(dict(kind="combine",p=p,k=k,row=row,gcd=h,bezout=[u,v],coefficients=[u,v,s,t],euclidean_steps=steps))
        w.see([columns,vectors])
    swap(0,next(i for i in range(4) if columns[i][0]!=ZERO))
    for k in range(1,4):combine(0,k,0)
    swap(1,next(i for i in range(1,4) if columns[i][1]!=ZERO))
    for k in range(2,4):combine(1,k,1)
    assert columns[2:]==[[ZERO,ZERO],[ZERO,ZERO]] and vectors[2:]==[[0]*4,[0]*4]
    u,v=vectors[:2]; b=transpose([u,matvec(j,u),v,matvec(j,v)])
    binv,bdet=inverse_det(b)
    assert abs(bdet)==1 and all(x.denominator==1 for row in binv for x in row)
    assert mm(j,b)==mm(b,J0)
    gb=mm(transpose(b),mm(g,b)); h=(gb[0][0],gb[2][2],(gb[0][2],gb[1][2]))
    assert realify(h)==gb
    return b,h,dict(rational_chart=c,chart_partner_index=partner,denominator=d,operations=operations,final_scaled_columns=columns,eliminated_original_columns=vectors[2:],basis=b,basis_determinant=bdet,hermitian=h)

def parse_input(case):
    if case["kind"]=="hermitian":
        h=(F(case["a"]),F(case["b"]),tuple(map(F,case["c"])))
        if len(h[2])!=2:raise ValueError("complex scalar requires two coordinates")
        g=realify(h);j=J0
    elif case["kind"]=="marked":
        g=[list(map(F,r)) for r in case["G"]];j=[list(map(F,r)) for r in case["J"]];h=None
        if len(g)!=4 or len(j)!=4 or any(len(r)!=4 for r in g+j):raise ValueError("expected 4 by 4 matrices")
        if any(x.denominator!=1 for row in j for x in row):raise ValueError("marking is not integral")
        j=[[int(x) for x in row] for row in j]
    else:raise ValueError("unknown input kind")
    positive(g)
    if mm(j,j)!=[[-x for x in r] for r in eye(4)] or mm(transpose(j),mm(g,j))!=g:raise ValueError("invalid Gaussian marking")
    return g,j,h

def solve(case, checkpoint=None):
    start=time.perf_counter();w=Work(case.get("work_limit",200000));out={"id":case["id"],"input":case};phases={}
    try:g,j,h=parse_input(case)
    except (ValueError,ZeroDivisionError,KeyError,TypeError) as e:
        out.update(status="rejected",reason=str(e),work=w.record(),phase_seconds={"validation":time.perf_counter()-start},elapsed_seconds=time.perf_counter()-start);return out
    phases["validation"]=time.perf_counter()-start;phase="chart_recovery";phase_start=time.perf_counter()
    w.see([g,j]);best=min(g[i][i] for i in range(4));idx=next(i for i in range(4) if g[i][i]==best);witness=[int(i==idx) for i in range(4)]
    out.update(original_gram=g,original_marking=j,initial_energy=best,minimum=best,witness=witness)
    if checkpoint is not None:checkpoint(enc(dict(id=case["id"],minimum=best,witness=witness,status="incumbent_only")))
    try:
        w.charge("validated_inputs")
        if h is None:b,h,recovery=recover(g,j,w)
        else:b=eye(4);recovery={"kind":"already_gaussian","basis":b,"hermitian":h}
        out["recovery"]=recovery;out["initial_hermitian"]=h
        phases[phase]=time.perf_counter()-phase_start;phase="hermitian_reduction";phase_start=time.perf_counter()
        a,bb,c=h;u=[[ONE,ZERO],[ZERO,ONE]];steps=[]
        denominator=lcm(a.denominator,bb.denominator,c[0].denominator,c[1].denominator)
        swap_bound=4*(denominator*a).numerator.bit_length()+1;swaps=0
        while True:
            w.charge("reduction_iterations");pre=(a,bb,c);q=nearc((c[0]/a,c[1]/a))
            bb2=bb-2*cm(cc(q),c)[0]+a*norm(q);c2=cs(c,(a*q[0],a*q[1]))
            assert bb2<=bb and abs(c2[0])<=a/2 and abs(c2[1])<=a/2
            for row in u:row[1]=cs(row[1],cm(q,row[0]))
            swap=bb2<F(3,4)*a
            if swap:
                swaps+=1;w.charge("hermitian_swaps");a,bb,c=bb2,a,cc(c2)
                for row in u:row[0],row[1]=row[1],row[0]
            else:bb,c=bb2,c2
            steps.append(dict(before=pre,quotient=q,after_size=(pre[0],bb2,c2),swap=swap,after=(a,bb,c)))
            w.see([a,bb,c,u,q]);assert swaps<=swap_bound
            if not swap:break
        out["reduction"]={"steps":steps,"transform":u,"reduced_hermitian":(a,bb,c),"common_denominator":denominator,"swap_count":swaps,"swap_bound":swap_bound}
        schur=bb-norm(c)/a
        assert schur>=a/4 and cs(cm(u[0][0],u[1][1]),cm(u[0][1],u[1][0])) in [ONE,cn(ONE),(F(0),F(1)),(F(0),F(-1))]
        phases[phase]=time.perf_counter()-phase_start;phase="completion";phase_start=time.perf_counter()
        candidates=[];winning_reduced=None
        for re in range(-2,3):
            for im in range(-2,3):
                z2=(re,im)
                if norm(z2)>4:continue
                if z2==(0,0):zs=[(1,0),(-1,0),(0,1),(0,-1)]
                else:
                    target=cn(cm((c[0]/a,c[1]/a),z2));zs=[(x,y) for x in nearest_all(target[0]) for y in nearest_all(target[1])]
                for z1 in zs:
                    w.charge("completion_candidates");z=(z1,z2);energy=henergy((a,bb,c),z)
                    zz=[ca(cm(row[0],z1),cm(row[1],z2)) for row in u];real=[zz[0][0],zz[0][1],zz[1][0],zz[1][1]]
                    original=matvec(b,real);assert all(F(v).denominator==1 for v in original);original=list(map(int,original));assert qvalue(g,original)==energy
                    candidates.append(dict(z=z,energy=energy))
                    if energy<best or winning_reduced is None and energy==best:
                        best=energy;witness=original;winning_reduced=z
                        # Atomic valid incumbent before the next possible Budget.
                        out.update(minimum=best,witness=witness)
                        if checkpoint is not None:checkpoint(enc(dict(id=case["id"],minimum=best,witness=witness,status="incumbent_only")))
                    w.see([z,energy,zz,original])
        assert len(candidates)<=52 and best==min(t["energy"] for t in candidates)
        out.update(status="complete",minimum=best,witness=witness,reduced_witness=winning_reduced,certificate={"a":a,"c_over_a":(c[0]/a,c[1]/a),"schur":schur,"schur_floor":a/4,"closed_second_norm_bound":4,"candidates":candidates})
    except Budget as e:out.update(status="incomplete",reason="work limit at "+str(e))
    phases[phase]=time.perf_counter()-phase_start
    out.update(work=w.record(),phase_seconds=phases,elapsed_seconds=time.perf_counter()-start)
    return enc(out)
