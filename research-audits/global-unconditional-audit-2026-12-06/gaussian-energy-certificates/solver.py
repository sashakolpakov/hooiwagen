"""Input-derived exact Gaussian interval proofs; numerical-energy complexity."""
from collections import Counter
from math import isqrt
from time import perf_counter

ZERO=(0,0)
ONE=(1,0)

class Budget(Exception):pass

class Work:
    def __init__(self,limit=200000):self.limit=limit;self.used=0;self.counts=Counter()
    def charge(self,name):
        self.used+=1;self.counts[name]+=1
        if self.used>self.limit:raise Budget('instrumented work limit')
    def note(self,*values):
        for value in values:
            if isinstance(value,(list,tuple)):
                self.note(*value)
            elif isinstance(value,int):
                self.counts['maximum_observed_integer_bits']=max(
                    self.counts['maximum_observed_integer_bits'],abs(value).bit_length())

def add(a,b):return(a[0]+b[0],a[1]+b[1])
def neg(a):return(-a[0],-a[1])
def sub(a,b):return add(a,neg(b))
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return(a[0],-a[1])
def norm(a):return a[0]*a[0]+a[1]*a[1]
def divexact(a,b):
    d=norm(b);z=mul(a,conj(b));assert d and all(v%d==0 for v in z)
    return tuple(v//d for v in z)

def bezout(d,m,w):
    a,b=d,m;ua,ub=ONE,ZERO;va,vb=ZERO,ONE;steps=[]
    while b!=ZERO:
        w.charge('gaussian_divisions');den=norm(b);numerator=mul(a,conj(b))
        q=tuple((2*v+den)//(2*den) for v in numerator)
        r=sub(a,mul(q,b));assert 2*norm(r)<=den
        un=sub(ua,mul(q,ub));vn=sub(va,mul(q,vb))
        steps.append({'a':a,'b':b,'quotient':q,'remainder':r})
        w.note(a,b,q,r,un,vn,den,numerator)
        a,b=b,r;ua,ub=ub,un;va,vb=vb,vn
    assert a!=ZERO and add(mul(ua,d),mul(va,m))==a
    return {'d':d,'m':m,'c':a,'u':ua,'v':va,'d_over_c':divexact(d,a),
            'm_over_c':divexact(m,a),'steps':steps}

def poly_add(*parts):
    out={}
    for p in parts:
        for mon,c in p.items():out[mon]=out.get(mon,0)+c
    return {m:c for m,c in out.items() if c}
def poly_scale(p,c):return {m:c*v for m,v in p.items() if c*v}
def poly_mul(p,q,w):
    out={}
    for a,c in p.items():
        for b,d in q.items():
            w.charge('polynomial_term_products');mon=tuple(x+y for x,y in zip(a,b))
            out[mon]=out.get(mon,0)+c*d;w.note(out[mon])
    return {m:c for m,c in out.items() if c}
def encode(p):return [{'powers':list(m),'coefficient':c} for m,c in sorted(p.items())]

def prepare(h,Q,w):
    a,b=h
    variables=[{tuple(int(i==j) for i in range(4)):1} for j in range(4)]
    x0,x1,k0,k1=variables
    hx0=poly_add(poly_scale(x0,a),poly_scale(x1,-b))
    hx1=poly_add(poly_scale(x0,b),poly_scale(x1,a))
    y0=poly_add(hx0,poly_scale(k0,Q));y1=poly_add(hx1,poly_scale(k1,Q))
    product=lambda p,q:poly_mul(p,q,w)
    square=lambda p:product(p,p)
    S=poly_add(square(x0),square(x1));T=poly_add(square(y0),square(y1))
    R=poly_add(product(x0,y0),product(x1,y1))
    I=poly_add(product(x0,y1),poly_scale(product(x1,y0),-1))
    L=poly_add(product(hx0,k0),product(hx1,k1),
               poly_scale(poly_add(square(k0),square(k1)),Q//2))
    U=poly_add(product(x0,k0),product(x1,k1))
    V=poly_add(product(x0,k1),poly_scale(product(x1,k0),-1))
    residuals={
      'norm_congruence':poly_add(T,poly_scale(S,-norm(h)),poly_scale(L,-2*Q)),
      'real_congruence':poly_add(R,poly_scale(S,-a),poly_scale(U,-Q)),
      'imag_congruence':poly_add(I,poly_scale(S,-b),poly_scale(V,-Q)),
      'rank_one':poly_add(product(S,T),poly_scale(square(R),-1),poly_scale(square(I),-1)),
      'line_real':poly_add(product(S,y0),poly_scale(product(R,x0),-1),product(I,x1)),
      'line_imag':poly_add(product(S,y1),poly_scale(product(R,x1),-1),poly_scale(product(I,x0),-1))}
    assert all(not p for p in residuals.values())
    basis=[[1,0,0,0],[0,1,0,0],[a,-b,Q,0],[b,a,0,Q]]
    gram=[[sum(basis[k][i]*basis[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    marking=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
    polynomials={'x0':x0,'x1':x1,'k0':k0,'k1':k1,'y0':y0,'y1':y1,
                 'S':S,'T':T,'R':R,'I':I,'L':L,'U':U,'V':V}
    w.note(basis,gram,marking)
    for p in polynomials.values():w.note(*p.values())
    return {'basis':basis,'gram':gram,'marking':marking,
            'polynomials':{k:encode(v) for k,v in polynomials.items()},
            'identity_residuals':{k:encode(v) for k,v in residuals.items()}}

def witness(h,Q,x,y):
    k=divexact(sub(y,mul(h,x)),(Q,0));e=norm(x)+norm(y)
    assert e>0
    return {'x':x,'y':y,'k':k,'coordinates':list(x+k),'energy':e}

def compile_case(case,work_limit=200000):
    started=perf_counter();w=Work(work_limit);proof={'energy_contexts':[]};out={'input':case}
    try:
        h=tuple(case['h']);Q=case['Q'];B=case['cap']
        if len(h)!=2 or any(type(v)is not int for v in h) or type(Q)is not int or Q<=0 or Q%2:
            raise ValueError('Require an integral Gaussian row and a positive even modulus')
        if type(B)is not int or B<0:raise ValueError('Require a nonnegative integral cap')
        w.note(h,Q,B);setup=perf_counter();proof['setup']=prepare(h,Q,w)
        out['setup_seconds']=perf_counter()-setup
        answer=None
        for S in range(B+1):
            for T in range(B-S+1):
                if S+T==0:continue
                w.charge('energy_context_attempts')
                row={'S':S,'T':T,'status':'started'};proof['energy_contexts'].append(row)
                residue=(T-norm(h)*S)%(2*Q);w.note(S,T,residue,S*T)
                if residue:
                    row.update(status='norm_congruence_reject',residue=residue)
                    w.charge('norm_congruence_rejects');continue
                w.charge('norm_congruence_survivors')
                if S==0:
                    if T<Q*Q:
                        row['status']='axis_bound_reject';w.charge('axis_bound_rejects');continue
                    answer=witness(h,Q,ZERO,(Q,0));row['status']='axis_witness';break
                radius=isqrt(S*T)
                Rs=list(range(-radius+(h[0]*S+radius)%Q,radius+1,Q))
                Is=list(range(-radius+(h[1]*S+radius)%Q,radius+1,Q))
                row.update(radius=radius,real_levels=Rs,imag_levels=Is,correlations=[])
                if not Rs or not Is:
                    row['status']='empty_correlation_interval';w.charge('empty_correlation_intervals');continue
                for R in Rs:
                    for I in Is:
                        w.charge('correlation_pair_attempts')
                        leaf={'R':R,'I':I,'status':'started'};row['correlations'].append(leaf)
                        if R*R+I*I!=S*T:
                            leaf['status']='rank_identity_reject';w.charge('rank_identity_rejects');continue
                        w.charge('rank_one_survivors');r=(R,I)
                        cert=bezout(sub(r,mul((S,0),h)),(S*Q,0),w)
                        g=tuple(cert['m_over_c']);Ng=norm(g)
                        leaf.update(bezout=cert,generator=g,generator_norm=Ng);w.note(g,Ng)
                        if Ng>S:
                            leaf['status']='generator_norm_reject';w.charge('generator_norm_rejects');continue
                        y=divexact(mul(r,g),(S,0));answer=witness(h,Q,g,y)
                        assert answer['energy']*S==Ng*(S+T) and answer['energy']<=B
                        leaf['status']='witness';row['status']='witness';break
                    if answer is not None:break
                if answer is not None:break
                row['status']='all_correlations_rejected'
            if answer is not None:break
        if answer is not None:out.update(status='witness',witness=answer,complete_exclusion=False)
        else:out.update(status='excluded',complete_exclusion=True)
    except Budget as error:out.update(status='incomplete',reason=str(error),complete_exclusion=False)
    except ValueError as error:out.update(status='invalid',reason=str(error),complete_exclusion=False)
    out.update(proof=proof,work=dict(w.counts),instrumented_work=w.used,work_limit=w.limit,
               seconds=perf_counter()-started)
    return out
