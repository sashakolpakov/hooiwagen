"""Exact one-step Hecke identity in the dyadic real quadratic quaternion algebra."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
import hashlib
import json
from math import isqrt
from pathlib import Path
import signal
import sys
import time

from flint import fmpq_mat,fmpz_mat

HERE=Path(__file__).resolve().parent
EXP=HERE.parents[1]/'experiments';sys.path.insert(0,str(EXP))
from deterministic_gram_lll import lll_basis
from exact_svp import ldl

N=8
ZERO=(0,0,0,0); ONE=(1,0,0,0); S=(0,1,0,-1)

def prod(x,y):
    z=[0]*4
    for i,v in enumerate(x):
        for j,w in enumerate(y):
            ij=i+j;z[ij%4]+=(1 if ij<4 else -1)*v*w
    return tuple(z)

def bar(x): return x[0],-x[3],-x[2],-x[1]
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def norm(x): return prod(x,bar(x))

def quat(x,y):
    a,b,c,d=x[:4],x[4:],y[:4],y[4:]
    return sub(prod(a,c),prod(b,bar(d)))+add(prod(a,d),prod(b,bar(c)))

def ident(n): return fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])
def rows(a): return [[int(t) for t in q] for q in a.tolist()]
def qint(a):
    v,d=a.numer_denom();assert d==1;return v

def select_rows(a,start,stop): return fmpz_mat([a.tolist()[i] for i in range(start,stop)])
def qcol(t): return fmpq_mat(len(t),1,list(t))

def basis():
    e=ident(4).tolist(); column=[]
    for a in e: column.append(tuple(int(k)*2 for k in a)+ZERO)
    for a in e:
        b=prod(tuple(map(int,a)),S);column.append(b+b)
    scaled=fmpz_mat(column).transpose();phys=fmpq_mat(scaled)/2
    assert abs(phys.det())==Fraction(1,4)
    inv=phys.inv();m=[]
    for col in scaled.transpose().tolist():
        a=tuple(map(int,col));op=fmpq_mat([quat(a,tuple(map(int,b))) for b in scaled.transpose().tolist()]).transpose()/4
        m.append(qint(inv*op))
    assert m[0]==ident(8)
    return scaled,phys,m


class Work:
    def __init__(self): self.counts=Counter();self.total=0
    def tick(self,k):
        self.counts[k]+=1;self.total+=1
        if self.total>2000000: raise TimeoutError('shared two-million-node cap')


def base_count(c,work):
    # Coordinates A=s*a=(0,u,v,u), B=s*b; positivity gives coefficient cap 2c².
    cap=2*c*c; table=defaultdict(list); radius=isqrt(cap)
    for u in range(-isqrt(cap//2),isqrt(cap//2)+1):
        for v in range(-isqrt(cap-2*u*u),isqrt(cap-2*u*u)+1):
            work.tick('parent_A');a=(0,u,v,u); key=(norm(a),tuple(t%2 for t in prod(a,S)));table[key].append(a)
    hits=[]
    def visit(q,x):
        work.tick('parent_B_prefix')
        if len(x)==4:
            b=tuple(x);key=(sub((cap,0,0,0),norm(b)),tuple(t%2 for t in prod(b,S)))
            for a in table.get(key,[]):
                work.tick('parent_match')
                assert sum(t*t for t in a+b)==cap and quat(a+b,a+b)==(-cap,0,0,0)+ZERO
                hits.append(a+b)
            return
        for t in range(-isqrt(q),isqrt(q)+1):visit(q-t*t,x+[t])
    visit(cap,[]);assert len(set(hits))==len(hits)
    return len(hits)


def mulk(x,y,p):return ((x[0]*y[0]+2*x[1]*y[1])%p,(x[1]*y[0]+x[0]*y[1])%p)
def negk(x,p):return -x[0]%p,-x[1]%p
def subk(x,y,p):return ((x[0]-y[0])%p,(x[1]-y[1])%p)

def reductions(scaled,p):
    # lower-CM root r=(1+i)/s where s²=2 and i=l*s, l²=-1/2 mod p.
    l=next(t for t in range(p) if (2*t*t+1)%p==0);r=(l,pow(2,-1,p));rb=(-l%p,pow(2,-1,p))
    assert mulk(r,rb,p)==(1,0) and mulk(mulk(r,r,p),mulk(r,r,p),p)==(p-1,0)
    def ev(x,t):
        out=(0,0)
        for u in reversed(x):
            a,b=mulk(out,t,p);out=((a+int(u))%p,b)
        return mulk(out,(pow(2,-1,p),0),p)
    cols=[]
    for col in scaled.transpose().tolist():
        a,b=col[:4],col[4:]
        cols.append((ev(a,r),negk(ev(b,r),p),ev(b,rb),ev(a,rb)))
    return cols


def null_mod_p(row,p):
    a=[list(r) for r in row];pivots=[];m=len(a);n=len(a[0]);h=0
    for j in range(n):
        i=next((i for i in range(h,m) if a[i][j]%p),None)
        if i is None:continue
        a[h],a[i]=a[i],a[h];iv=pow(a[h][j],-1,p);a[h]=[x*iv%p for x in a[h]]
        for i in range(m):
            if i!=h:
                t=a[i][j];a[i]=[(x-t*y)%p for x,y in zip(a[i],a[h])]
        pivots.append(j);h+=1
        if h==m:break
    assert h==4
    out=[]
    for j in range(n):
        if j in pivots:continue
        x=[0]*n;x[j]=1
        for i,k in enumerate(pivots):x[k]=-a[i][j]%p
        out.append(x)
    return out


def left_ideal(t,p,cols,ops):
    constraints=[]
    for a,b,c,d in cols:
        v=(a,c) if t is None else (subk(b,mulk(t,a,p),p),subk(d,mulk(t,c,p),p))
        constraints.append(list(v[0]+v[1]))
    eq=fmpz_mat(constraints).transpose();null=null_mod_p(rows(eq),p)
    vecs=null+rows(p*ident(8));h=select_rows(fmpz_mat(vecs).hnf(),0,8).transpose()
    assert abs(h.det())==p**4 and all(int(x)%p==0 for x in (eq*h).entries())
    iv=fmpq_mat(h).inv()
    assert all((iv*op*h).numer_denom()[1]==1 for op in ops)
    return h


def right_order(h,ops,p):
    # Every right multiplier lies in p^-1 M since pM⊂I⊂M. Use all eight I columns.
    hi=fmpq_mat(h).inv();constraints=[]; mats=[]
    for x in h.transpose().tolist():
        mat=fmpz_mat(8,8)
        for i,c in enumerate(x):mat+=int(c)*ops[i]
        mats.append(mat);constraints.extend((hi*mat/p).tolist())
    dual=fmpq_mat(constraints+ident(8).tolist());dualnum,dd=dual.numer_denom()
    dualbasis=select_rows(dualnum.hnf(),0,8)
    # Rows of dualbasis/dd pair integrally with the column coordinates c of y=c/p.
    right=(dd*fmpq_mat(dualbasis).inv())/p
    assert abs(right.det())==1
    assert all((hi*mat*right).numer_denom()[1]==1 for mat in mats)
    # Both ordinary neighbor indices are p².  [M+R:M] from its column HNF.
    union=fmpq_mat(ident(8).tolist()+right.transpose().tolist());u,ud=union.numer_denom()
    uh=select_rows(u.hnf(),0,8)
    assert Fraction(abs(int(uh.det())),int(ud)**8)==Fraction(1,p*p)
    return right


def enumerate_roots(v,work):
    num,den=v.numer_denom()
    eq=fmpz_mat([[num[0,j] for j in range(8)],[num[1,j]-num[3,j] for j in range(8)]])
    reduced,t=eq.transpose().hnf(transform=True);assert eq.rank()==2 and abs(t.det())==1
    kernel=select_rows(t,2,8).transpose();assert eq*kernel==fmpz_mat(2,6)
    pure=v*kernel;g,div=(pure.transpose()*pure).numer_denom()
    change=fmpz_mat(lll_basis(rows(g)));pure=pure*change;gram=change.transpose()*g*change
    lower,d=ldl(rows(gram));xx=[0]*6;counts=Counter();inv=v.inv()
    def visit(i,used):
        work.tick('neighbor_pure_prefix')
        if i<0:
            if used!=div:return
            work.tick('neighbor_trace_grade_one')
            vec=pure*fmpz_mat(6,1,xx);b,den=vec.numer_denom();x=tuple(map(int,b.entries()));den=int(den)
            if quat(x,x)!=(-den*den,0,0,0)+ZERO:return
            # zeta=(1+T)/s gives the unique index-two overorder O_K over D[i].
            a=sub(x[:4],(-den,0,0,0));z=qcol(prod(a,S)+prod(x[4:],S))/(2*den)
            full=(inv*z).numer_denom()[1]==1
            counts['full_OK' if full else 'optimal_Di']+=1
            return
        center=sum((lower[j][i]*xx[j] for j in range(i+1,6)),Fraction(0));num,ds=center.numerator,center.denominator
        r2=(div-used)*ds*ds/d[i];r=isqrt(r2.numerator//r2.denominator)
        for a in range(-((r+num)//ds),(r-num)//ds+1):
            xx[i]=a;visit(i-1,used+d[i]*(Fraction(a)+center)**2)
    visit(5,Fraction(0));return counts


def case(p):
    start=time.monotonic();work=Work();rowsout=[];seen=set();right_seen=set();r={'p':p,'neighbors_requested':p*p+1,'neighbors':rowsout,'stage':'setup'}
    def stop(signum,frame): raise TimeoutError('60-second case wall cap')
    signal.signal(signal.SIGALRM,stop);signal.alarm(60)
    try:
        scaled,phys,ops=basis();cols=reductions(scaled,p)
        r['stage']='base_N1';r['N1']=base_count(1,work)
        r['stage']='base_N1_independent';base=enumerate_roots(phys,work);r['base_N1_strata']=dict(base);assert sum(base.values())==r['N1']
        r['stage']='base_Np';r['Np']=base_count(p,work)
        for t in [(a,b) for a in range(p) for b in range(p)]+[None]:
            r['stage']='left ideal';r['current_line']=t;before=work.total
            h=left_ideal(t,p,cols,ops);sig=tuple(map(int,h.entries()));assert sig not in seen;seen.add(sig)
            r['stage']='right order';order=right_order(h,ops,p)
            on,od=order.numer_denom();oi=(int(od),tuple(map(int,on.transpose().hnf().entries())));assert oi not in right_seen;right_seen.add(oi)
            r['stage']='pure roots';counts=enumerate_roots(phys*order,work)
            rowsout.append(dict(line=t,count=sum(counts.values()),optimal_Di=counts['optimal_Di'],full_OK=counts['full_OK'],nodes=work.total-before))
        r['stage']='identity';r['sum_N1']=sum(z['count'] for z in rowsout)
        r['sum_optimal_Di']=sum(z['optimal_Di'] for z in rowsout);r['sum_full_OK']=sum(z['full_OK'] for z in rowsout)
        assert r['sum_N1']==r['N1']+r['Np'];r['status']='complete'
    except TimeoutError as e:r['status']='timeout';r['failure']=str(e)
    except Exception as e:r['status']='error';r['failure']=repr(e)
    finally:signal.alarm(0)
    r.update(seconds=round(time.monotonic()-start,5),actual_ideals_built=len(seen),distinct_right_orders=len(right_seen),nodes=work.total,work=dict(work.counts));return r


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    arg=argparse.ArgumentParser();g=arg.add_mutually_exclusive_group(required=True);g.add_argument('--freeze',action='store_true');g.add_argument('--run',action='store_true');args=arg.parse_args()
    deps=[HERE/'hecke_replay.py',HERE/'PROTOCOL.md']+[EXP/name for name in ('quaternion_norm_ideals.gp','deterministic_gram_lll.py','exact_svp.py','scalar_schur.py','sunit_probe.py')]
    manifest=dict(source_sha256={p.name:sha(p) for p in deps},p=[3,11],n=4,field='Q(sqrt(2))',per_case_nodes=2000000,per_case_wall_seconds=60)
    path=HERE/'manifest.json';results=HERE/'results.json'
    if args.freeze:
        with path.open('x') as s:json.dump(manifest,s,indent=2);s.write('\n')
        print(sha(path));return
    assert json.loads(path.read_text())==manifest and not results.exists();data=[]
    for p in manifest['p']:
        data.append(case(p));results.write_text(json.dumps(data,indent=2)+'\n')
        r=data[-1];print(p,r['status'],len(r['neighbors']),r['nodes'],r['seconds'],r.get('failure',''),flush=True)

if __name__=='__main__':main()
