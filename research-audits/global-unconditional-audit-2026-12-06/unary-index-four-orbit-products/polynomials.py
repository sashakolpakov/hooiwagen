"""Rational signed-remainder certificates; no numerical root decisions."""
from fractions import Fraction as F
from math import gcd,lcm

class Polynomials:
    def __init__(self):self.counts={};self.max_observed_numeric_bits=0
    def observe(self,*polys):
        for p in polys:
            for z in p:
                z=F(z);self.max_observed_numeric_bits=max(self.max_observed_numeric_bits,abs(z.numerator).bit_length(),z.denominator.bit_length())
    def charge(self,k):self.counts[k]=self.counts.get(k,0)+1
    def clean(self,p):
        p=list(map(F,p))
        while p and not p[-1]:p.pop()
        self.observe(p);return p
    def add(self,a,b):
        self.charge('polynomial_additions');self.observe(a,b)
        return self.clean([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
    def scale(self,a,c):
        self.charge('polynomial_scalings');self.observe(a,[c]);return self.clean([x*c for x in a])
    def sub(self,a,b):return self.add(a,self.scale(b,-1))
    def mul(self,a,b):
        self.charge('polynomial_multiplications');self.observe(a,b)
        if not a or not b:return []
        out=[F(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):out[i+j]+=x*y
        return self.clean(out)
    def divmod(self,a,b):
        self.charge('polynomial_divisions');a=self.clean(a);b=self.clean(b);assert b
        q=[F(0)]*max(0,len(a)-len(b)+1)
        while len(a)>=len(b):
            k=len(a)-len(b);c=a[-1]/b[-1];q[k]=c
            for j,x in enumerate(b):a[j+k]-=c*x
            a=self.clean(a)
        return self.clean(q),a
    def primitive(self,a):
        a=self.clean(a);assert a
        den=lcm(*(x.denominator for x in a));ints=[int(x*den) for x in a];content=gcd(*ints)
        assert content>0
        scale=F(den,content);out=self.clean([x*scale for x in a]);assert scale>0
        return out,scale
    def evaluate(self,p,x):
        self.charge('polynomial_evaluations');self.observe(p,[x]);out=F(0)
        for c in reversed(p):out=out*x+c
        self.observe([out]);return out
    def variation(self,chain,x):
        vals=[self.evaluate(p,x) for p in chain];signs=[(v>0)-(v<0) for v in vals]
        nz=[s for s in signs if s];v=sum(a!=b for a,b in zip(nz,nz[1:]))
        return dict(signs=signs,variation=v)
    def chain(self,p,g):
        p=self.clean(p);g=self.clean(g);assert len(g)<len(p)
        if not g:return dict(kind='zero',query=[],chain=[])
        den=lcm(*(x.denominator for x in g));gi=self.scale(g,den)
        derivative=[i*p[i] for i in range(1,len(p))]
        initial_q,r=self.divmod(self.mul(derivative,gi),p);assert r
        s,scale=self.primitive(r);chain=[p,s];steps=[]
        while True:
            q,r=self.divmod(chain[-2],chain[-1])
            if not r:
                steps.append(dict(quotient=q,next=[],positive_scale=None));break
            nxt,sc=self.primitive(self.scale(r,-1));steps.append(dict(quotient=q,next=nxt,positive_scale=sc));chain.append(nxt)
        self.charge('signed_remainder_chains')
        return dict(kind='nonzero',query=g,query_denominator=den,integer_query=gi,
                    initial_quotient=initial_q,initial_positive_scale=scale,chain=chain,steps=steps)
    def decide(self,certificate,interval):
        if certificate['kind']=='zero':return dict(left=None,right=None,sign=0)
        lo,hi=map(F,interval);left=self.variation(certificate['chain'],lo);right=self.variation(certificate['chain'],hi)
        sign=left['variation']-right['variation'];assert sign in (-1,1)
        return dict(left=left,right=right,sign=sign)
    def minimal(self,degree):
        assert degree>=4 and degree&(degree-1)==0
        a=[F(2)];b=[F(0),F(1)]
        for _ in range(1,degree):a,b=b,self.sub([F(0)]+b,a)
        assert len(b)==degree+1 and b[-1]==1
        return b
    def isolate(self,degree):
        p=self.minimal(degree);cert=self.chain(p,[F(1)]);chain=cert['chain'];events=[];leaves=[]
        def count(lo,hi):return self.variation(chain,lo)['variation']-self.variation(chain,hi)['variation']
        assert self.evaluate(p,F(-2)) and self.evaluate(p,F(2));assert count(F(-2),F(2))==degree
        stack=[(F(-2),F(2),degree)]
        while stack:
            lo,hi,n=stack.pop();assert n>0
            if n==1 and lo*hi>0:leaves.append([lo,hi]);continue
            mid=(lo+hi)/2;assert self.evaluate(p,mid)!=0
            left=count(lo,mid);right=n-left;events.append(dict(interval=[lo,hi],count=n,midpoint=mid,left_count=left,right_count=right))
            if right:stack.append((mid,hi,right))
            if left:stack.append((lo,mid,left))
        leaves.sort(key=lambda t:t[0],reverse=True);assert len(leaves)==degree
        assert all(a[0]>=b[1] for a,b in zip(leaves,leaves[1:])) and all(x[0]>0 for x in leaves[:degree//2])
        return dict(polynomial=p,sturm=cert,events=events,intervals=leaves,
                    odd_exponents=list(range(1,2*degree,2)),root_count=degree,positive_root_count=degree//2)
