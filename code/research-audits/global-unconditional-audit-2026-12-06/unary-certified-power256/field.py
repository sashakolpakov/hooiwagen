"""Power-basis arithmetic and complete dyadic-field square roots."""
from fractions import Fraction as F
from itertools import permutations
import exact as e

class Field:
    def __init__(self,d,counts=None):
        assert d>=2 and d&(d-1)==0
        self.d=d;self.zero=(F(0),)*d;self.one=(F(1),)+(F(0),)*(d-1)
        self.basis=tuple(tuple(F(i==j) for i in range(d)) for j in range(d))
        self.w=self.basis[1];self.counts=counts if counts is not None else {}
    def charge(self,k,n=1):self.counts[k]=self.counts.get(k,0)+n
    def add(self,a,b):return tuple(x+y for x,y in zip(a,b))
    def neg(self,a):return tuple(-x for x in a)
    def sub(self,a,b):return self.add(a,self.neg(b))
    def scale(self,a,c):return tuple(x*c for x in a)
    def mul(self,a,b):
        self.charge('field_multiplications');out=[F(0)]*self.d
        for i,x in enumerate(a):
            if not x:continue
            for j,y in enumerate(b):
                if not y:continue
                self.charge('field_coefficient_products')
                out[(i+j)%self.d]+=x*y*(1 if i+j<self.d else -1)
        return tuple(out)
    def conj(self,a):return (a[0],)+tuple(-a[self.d-j] for j in range(1,self.d))
    def matrix(self,a):return e.mat([[a[(i-j)%self.d]*(1 if i>=j else -1) for j in range(self.d)] for i in range(self.d)])
    def inv(self,a):
        assert a!=self.zero;self.charge('field_inversions')
        return e.col(self.matrix(a).inv(),0)
    def div(self,a,b):return self.mul(a,self.inv(b))
    def total(self,items):
        a=self.zero
        for b in items:a=self.add(a,b)
        return a
    def real_norm(self,a):
        assert self.conj(a)==a
        self.charge('real_field_norms');x=e.frac(self.matrix(a).det());r=e.qsqrt(x)
        assert r is not None and r>0
        return r
    def ideal(self,generators):
        assert any(a!=self.zero for a in generators)
        self.charge('ideal_acquisitions')
        out=e.lattice([self.mul(a,t) for a in generators for t in self.basis])
        out['norm']=abs(e.frac(e.mat(out['integer_basis']).det()))/out['denominator']**self.d
        return out
    def coefficients(self,c):return tuple(F(x) for x in c[:self.d]),tuple(F(x) for x in c[self.d:])
    def pairing(self,c,d,k):
        return self.total(self.mul(self.mul(c[i],k[i][j]),self.conj(d[j])) for i in range(2) for j in range(2))
    def gram(self,h):
        d=self.d
        return e.mat([[h[i//d][j//d][((j%d)-(i%d))%d]*(1 if j%d>=i%d else -1)
                       for j in range(2*d)] for i in range(2*d)])
    def recover(self,g):
        d=self.d;h=[]
        for a in range(2):
            h.append([tuple([e.frac(g[d*a,d*b])]+[-e.frac(g[d*a+d-k,d*b]) for k in range(1,d)]) for b in range(2)])
        assert all(h[j][i]==self.conj(h[i][j]) for i in range(2) for j in range(2)) and self.gram(h)==g
        return h
    def inverse2(self,h):
        delta=self.sub(self.mul(h[0][0],h[1][1]),self.mul(h[0][1],h[1][0]));di=self.inv(delta)
        return [[self.mul(di,h[1][1]),self.neg(self.mul(di,h[0][1]))],
                [self.neg(self.mul(di,h[1][0])),self.mul(di,h[0][0])]]
    def kernel(self,h):
        hi=self.inverse2(h);eta=[[hi[j][i] for j in range(2)] for i in range(2)]
        monomials=((0,0),(0,1),(1,1));base=[]
        for aa in monomials:
            row=[]
            for bb in monomials:
                self.charge('kernel_permanent_terms',2)
                row.append(self.scale(self.total(self.mul(eta[aa[0]][bb[p[0]]],eta[aa[1]][bb[p[1]]])
                                                for p in permutations(range(2))),F(1,2)))
            base.append(row)
        transform=((self.one,self.zero,self.w),(self.zero,self.one,self.zero))
        k=[[self.total(self.mul(self.mul(transform[i][a],base[a][b]),self.conj(transform[j][b]))
                        for a in range(3) for b in range(3)) for j in range(2)] for i in range(2)]
        return dict(monomial_kernel=base,transform=transform,kernel=k)
    def value(self,x,y):return self.add(self.mul(x,x),self.mul(self.w,self.mul(y,y))),self.mul(x,y)

    def square_roots(self,a,trace=None):
        """Return every square root, with a complete recursion transcript."""
        if trace is None:trace=[]
        self.charge('square_root_calls');record=dict(degree=self.d,input=a,branches=[],roots=[]);trace.append(record)
        if a==self.zero:
            record['kind']='zero';record['roots']=[self.zero];return [self.zero]
        roots=[]
        if self.d==2:
            record['kind']='gaussian';real,imag=a;r=e.qsqrt(real*real+imag*imag)
            record['norm_square_root']=r
            if r is not None:
                x=e.qsqrt((r+real)/2);y=e.qsqrt((r-real)/2)
                record['half_sum_roots']=[x,y]
                if x is not None and y is not None:
                    for sx in (1,-1):
                        for sy in (1,-1):
                            z=(sx*x,sy*y)
                            if self.mul(z,z)==a and z not in roots:roots.append(z)
        else:
            sub=Field(self.d//2,self.counts);aa=tuple(a[::2]);bb=tuple(a[1::2])
            record['lower_parts']=[aa,bb]
            def lift(u,v):return tuple(t for pair in zip(u,v) for t in pair)
            if bb==sub.zero:
                record['kind']='pure_lower'
                for label,value in (('lower',aa),('pure_generator',sub.div(aa,sub.w))):
                    local=[];rr=sub.square_roots(value,local);record['branches'].append(dict(label=label,trace=local))
                    for z in rr:roots.append(lift(z,sub.zero) if label=='lower' else lift(sub.zero,z))
            else:
                record['kind']='mixed';delta=sub.sub(sub.mul(aa,aa),sub.mul(sub.w,sub.mul(bb,bb)))
                local=[];ts=sub.square_roots(delta,local);record['branches'].append(dict(label='discriminant',trace=local))
                for t in ts:
                    local=[];us=sub.square_roots(sub.scale(sub.add(aa,t),F(1,2)),local)
                    record['branches'].append(dict(label='half_sum',t=t,trace=local))
                    for u in us:
                        if u==sub.zero:continue
                        v=sub.div(bb,sub.scale(u,2));z=lift(u,v)
                        if self.mul(z,z)==a:roots.append(z)
        roots=sorted(set(roots));assert len(roots)<=2 and all(self.mul(z,z)==a for z in roots)
        record['roots']=roots;return roots
