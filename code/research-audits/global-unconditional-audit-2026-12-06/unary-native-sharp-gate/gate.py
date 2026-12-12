"""Exact intrinsic binary-quadratic sharp product in the original real field."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from polynomials import Polynomials

def vector(a):return tuple(map(F,a))

class Gate:
    def __init__(self,h,kernel,roots,counts=None):
        self.counts=counts if counts is not None else {};self.f=Field(16,self.counts);self.big=Field(32,self.counts)
        self.h=[[vector(a) for a in row] for row in h];self.kernel=[[vector(a) for a in row] for row in kernel]
        self.roots=roots;self.poly=Polynomials();self.p=self.poly.p16();assert self.p==list(map(F,roots['polynomial']))
        self.intervals=[[F(x) for x in v] for v in roots['intervals']]
        f=self.f;b=self.big;h=self.h
        assert h[0][0]==h[1][1] and h[1][0]==f.mul(f.w,h[0][1])
        assert all(h[j][i]==f.conj(h[i][j]) for i in range(2) for j in range(2))
        t=((f.zero,f.w),(f.one,f.zero))
        invariant=[[f.total(f.mul(f.mul(t[k][i],h[k][l]),f.conj(t[l][j])) for k in range(2) for l in range(2)) for j in range(2)] for i in range(2)]
        assert invariant==h
        self.c=b.add(self.embed(h[0][0]),b.mul(b.w,self.embed(h[0][1])))
        assert self.c!=b.zero and b.conj(self.c)==self.c
        self.cinv2=b.mul(b.inv(self.c),b.inv(self.c))
        self.det=f.sub(f.mul(h[0][0],h[1][1]),f.mul(h[0][1],h[1][0]));assert self.det!=f.zero
        self.detinv2=f.mul(f.inv(self.det),f.inv(self.det))
        self.cheb=[[F(2)],[F(0),F(1)]]
        for _ in range(1,15):self.cheb.append(self.poly.sub([F(0)]+self.cheb[-1],self.cheb[-2]))
        self.theta=b.add(b.w,b.conj(b.w));self.context=dict(hermitian=h,metric_element=self.c,determinant=self.det,invariance=True)
    def embed(self,a):return tuple(z for x in a for z in (x,F(0)))
    def tau(self,a):return tuple(x*((-1)**j) for j,x in enumerate(a))
    def automorphism(self,a,k):
        assert k%2;out=[F(0)]*32
        for j,x in enumerate(a):
            q,r=divmod(j*k,32);out[r]+=x*((-1)**q)
        return tuple(out)
    def real_polynomial(self,a):
        b=self.big;assert b.conj(a)==a and a[16]==0
        out=[a[0]]
        for j in range(1,16):out=self.poly.add(out,self.poly.scale(self.cheb[j],a[j]))
        value=b.zero
        for x in reversed(out):value=b.add(b.mul(value,self.theta),b.scale(b.one,x))
        assert value==a
        return out
    def decide(self,a,interval_indices):
        pol=self.real_polynomial(a);certificate=self.poly.chain(self.p,pol)
        decisions=[dict(interval_index=i,**self.poly.decide(certificate,self.intervals[i])) for i in interval_indices]
        return dict(element=a,polynomial=pol,certificate=certificate,decisions=decisions)
    def evaluate(self,a,b,ideal_norm,cap):
        started=time.monotonic();f=self.f;big=self.big;a=vector(a);b=vector(b);ideal_norm=F(ideal_norm)
        assert (a,b)!=(f.zero,f.zero) and ideal_norm>0 and cap>0
        beta=big.add(big.scale(self.embed(a),F(1,2)),big.scale(big.mul(self.embed(b),big.conj(big.w)),F(1,4)))
        u=big.scale(big.mul(big.mul(beta,big.conj(beta)),self.cinv2),4);tu=self.tau(u)
        assert big.conj(u)==u and u!=big.zero
        kappa=f.pairing((a,b),(a,b),self.kernel)
        determinant=f.sub(f.mul(f.mul(a,a),f.w),f.scale(f.mul(b,b),F(1,4)))
        delta=f.mul(f.mul(determinant,f.conj(determinant)),self.detinv2)
        assert big.add(u,tu)==self.embed(kappa) and big.mul(u,tu)==self.embed(delta)
        branch=self.decide(big.sub(u,tu),list(range(8)));selected=[];product=big.one
        for entry,k in zip(branch['decisions'],range(1,16,2)):
            first=self.automorphism(u,k);second=self.automorphism(tu,k)
            assert second==self.automorphism(u,32-k)
            value=first if entry['sign']>=0 else second
            selected.append(dict(exponent=k,sign=entry['sign'],first=first,second=second,selected=value))
            product=big.mul(product,value)
        score=big.scale(product,F(cap**16,1)/ideal_norm)
        final=self.decide(big.sub(score,big.one),[0]);sign=final['decisions'][0]['sign']
        return dict(coefficients=[a,b],cap=cap,ideal_norm=ideal_norm,beta=beta,u=u,tau_u=tu,kappa=kappa,delta=delta,
                    branch_query=branch,selected=selected,sharp_product=product,normalized_score=score,final_query=final,
                    final_sign=sign,accepted=sign<0,status='PASS' if sign<0 else 'REFUSED_FIXED_DIRECTION',
                    seconds=time.monotonic()-started)
    def work(self):
        return dict(field_calls=dict(self.counts),polynomial_calls=dict(self.poly.counts),
                    polynomial_max_observed_numeric_bits=self.poly.max_observed_numeric_bits)

def image_ideal(field,a,b,value_basis):
    started=time.monotonic();images=[];field.charge('complete_image_ideal_acquisitions')
    for j in range(value_basis.ncols()):
        x,y=field.coefficients(e.col(value_basis,j));images.append(field.add(field.mul(a,x),field.mul(b,y)))
    out=e.lattice(images);assert e.integral(e.mat(out['basis']))
    field.charge('image_ideal_determinants')
    out['norm']=abs(e.frac(e.mat(out['integer_basis']).det()))/out['denominator']**field.d
    out['images']=images;out['image_seconds']=time.monotonic()-started
    return out
