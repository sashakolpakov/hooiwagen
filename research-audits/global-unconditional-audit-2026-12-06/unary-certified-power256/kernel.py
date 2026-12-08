"""Tracked fixed-degree exact arithmetic and a single power-256 recurrence.

Counts are explicit primitive calls, not Fraction implementation internals.
Every rational operand/result within this core contributes to the bit maximum.
"""
from fractions import Fraction as Q
import hashlib,json,time
POWER=256

class Arithmetic:
    def __init__(self):self.counts={};self.max_bits=0
    def count(self,k):self.counts[k]=self.counts.get(k,0)+1
    def observe(self,*xs):
        for x in xs:
            x=Q(x);self.max_bits=max(self.max_bits,abs(x.numerator).bit_length(),x.denominator.bit_length())
    def op(self,name,a,b=None):
        a=Q(a);self.observe(a);self.count(name)
        if b is not None:b=Q(b);self.observe(b)
        if name=='rational_add':r=a+b
        elif name=='rational_subtract':r=a-b
        elif name=='rational_multiply':r=a*b
        elif name=='rational_divide':r=a/b
        elif name=='rational_negate':r=-a
        else:raise AssertionError(name)
        self.observe(r);return r
    def add(self,a,b):return self.op('rational_add',a,b)
    def sub(self,a,b):return self.op('rational_subtract',a,b)
    def mul(self,a,b):return self.op('rational_multiply',a,b)
    def div(self,a,b):return self.op('rational_divide',a,b)
    def neg(self,a):return self.op('rational_negate',a)
    def power(self,a,n):
        assert n>=0;self.count('rational_power');self.observe(a,n)
        r=Q(a)**n;self.observe(r);return r
    def snapshot(self):return dict(explicit_calls=dict(self.counts),max_observed_rational_bits=self.max_bits)

class Field:
    def __init__(self,d,arithmetic):
        assert d in (2,4);self.d=d;self.a=arithmetic
        self.zero=(Q(0),)*d;self.one=(Q(1),)+(Q(0),)*(d-1)
        self.w=(Q(0),Q(1))+(Q(0),)*(d-2)
    def parse(self,x):
        z=tuple(map(Q,x));assert len(z)==self.d;self.a.observe(*z);return z
    def add(self,x,y):self.a.count('field_add');return tuple(self.a.add(u,v) for u,v in zip(x,y))
    def sub(self,x,y):self.a.count('field_subtract');return tuple(self.a.sub(u,v) for u,v in zip(x,y))
    def scale(self,x,c):self.a.count('field_scale');return tuple(self.a.mul(u,c) for u in x)
    def neg(self,x):self.a.count('field_negate');return tuple(self.a.neg(u) for u in x)
    def conj(self,x):self.a.count('field_conjugate');return (x[0],)+tuple(self.a.neg(x[self.d-j]) for j in range(1,self.d))
    def mul(self,x,y):
        self.a.count('field_multiply');z=[Q(0)]*self.d
        for i,u in enumerate(x):
            for j,v in enumerate(y):
                p=self.a.mul(u,v);k=(i+j)%self.d
                z[k]=self.a.add(z[k],p) if i+j<self.d else self.a.sub(z[k],p)
        return tuple(z)
    def inv(self,x):
        self.a.count('field_inverse')
        if self.d==2:
            den=self.a.add(self.a.mul(x[0],x[0]),self.a.mul(x[1],x[1]))
            return self.a.div(x[0],den),self.a.div(self.a.neg(x[1]),den)
        low=Field(2,self.a);u=x[::2];v=x[1::2]
        den=low.sub(low.mul(u,u),low.mul(low.w,low.mul(v,v)));di=low.inv(den)
        a=low.mul(u,di);b=low.neg(low.mul(v,di))
        return tuple(z for pair in zip(a,b) for z in pair)
    def div(self,x,y):self.a.count('field_divide');return self.mul(x,self.inv(y))
    def absolute_square(self,x):return self.mul(x,self.conj(x))
    def real_norm(self,x):
        self.a.count('real_field_norm');assert x==self.conj(x)
        if self.d==2:assert x[1]==0;return x[0]
        assert x[2]==0 and x[3]==-x[1]
        return self.a.sub(self.a.mul(x[0],x[0]),self.a.mul(2,self.a.mul(x[1],x[1])))

def digest_step(h,index,value):
    h.update((json.dumps([index,[str(x) for x in value]],separators=(',',':'))+'\n').encode())

def compute(d,h,abc,ideal_norm,cap,kind,checkpoint=lambda _:None,expected_kappa=None):
    started=time.monotonic();a=Arithmetic();f=Field(d,a)
    h=[[f.parse(x) for x in row] for row in h];abc=[f.parse(x) for x in abc]
    aa,bb,cc=abc;jn=Q(ideal_norm);assert jn>0 and cap>0
    det=f.sub(f.mul(h[0][0],h[1][1]),f.mul(h[0][1],h[1][0]))
    assert h[0][0]==f.conj(h[0][0]) and h[1][1]==f.conj(h[1][1]) and h[0][1]==f.conj(h[1][0])
    detq=f.sub(f.mul(aa,cc),f.scale(f.mul(bb,bb),Q(1,4)))
    delta=f.div(f.absolute_square(detq),f.mul(det,det))
    if kind=='xy':
        assert aa==cc==f.zero and bb!=f.zero
        cov00=f.div(h[1][1],det);cov11=f.div(h[0][0],det);cov01=f.div(f.neg(h[1][0]),det)
        kappa=f.scale(f.mul(f.absolute_square(bb),f.add(f.mul(cov00,cov11),f.absolute_square(cov01))),Q(1,2))
    else:
        assert kind=='pure' and aa!=f.zero and bb==cc==f.zero
        cov00=f.div(h[1][1],det);kappa=f.mul(f.absolute_square(aa),f.mul(cov00,cov00))
    assert kappa==f.conj(kappa) and delta==f.conj(delta)
    if expected_kappa is not None:assert kappa==f.parse(expected_kappa)
    previous,current=f.one,kappa;hh=hashlib.sha256();digest_step(hh,0,previous);digest_step(hh,1,current)
    for s in range(1,POWER):
        coefficient=a.div(a.mul(4,a.mul(s,s)),a.mul(a.sub(a.mul(2,s),1),a.add(a.mul(2,s),1)))
        nxt=f.sub(f.mul(kappa,current),f.scale(f.mul(delta,previous),coefficient))
        previous,current=current,nxt;a.count('recurrence_update');digest_step(hh,s+1,current)
        if (s+1)%32==0:checkpoint(dict(completed_power=s+1,transcript_sha256=hh.hexdigest(),arithmetic=a.snapshot()))
    nt=f.real_norm(current);assert nt>0
    ip=a.power(jn,POWER);cp=a.power(cap,d*POWER);score=a.div(a.mul(nt,cp),ip)
    return dict(field_degree=d,power=POWER,kind=kind,hermitian=h,coefficients=abc,ideal_norm=jn,cap=cap,
                metric_determinant=det,quadratic_determinant=detq,kappa=kappa,delta=delta,T_final=current,
                norm_T=nt,ideal_power=ip,cap_exponent=d*POWER,cap_power=cp,score=score,accepted=score<1,
                transcript_sha256=hh.hexdigest(),arithmetic=a.snapshot(),seconds=time.monotonic()-started)
