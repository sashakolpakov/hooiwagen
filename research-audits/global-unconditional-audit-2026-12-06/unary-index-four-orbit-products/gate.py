"""Exact four-way sharp product; all comparisons have signed-chain proofs."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from polynomials import Polynomials
from orbit import vec,embed,auto,fpow

class Gate:
    def __init__(self,prepared,roots,counts=None):
        self.counts=counts if counts is not None else {};self.n=prepared['n'];self.d=self.n//4;self.m=self.n//8
        self.f=Field(self.d,self.counts);self.big=Field(self.n,self.counts);self.c=vec(prepared['metric_element'])
        self.cinv=self.big.inv(self.c);self.poly=Polynomials();self.p=self.poly.minimal(self.n//2)
        assert self.p==list(map(F,roots['polynomial']))
        self.intervals=[[F(x) for x in v] for v in roots['intervals']];assert len(self.intervals)==self.n//2
        self.theta=self.big.add(self.big.w,self.big.conj(self.big.w));self.cheb=[[F(2)],[F(0),F(1)]]
        for _ in range(1,self.n//2-1):self.cheb.append(self.poly.sub([F(0)]+self.cheb[-1],self.cheb[-2]))
        self.tau=1+self.n//2
        assert pow(self.tau,4,2*self.n)==1 and pow(self.tau,2,2*self.n)!=1
    def real_polynomial(self,a):
        big=self.big;assert big.conj(a)==a and a[self.n//2]==0
        out=[a[0]]
        for j in range(1,self.n//2):out=self.poly.add(out,self.poly.scale(self.cheb[j],a[j]))
        z=big.zero
        for x in reversed(out):z=big.add(big.mul(z,self.theta),big.scale(big.one,x))
        assert z==a
        return out
    def query(self,a):
        pol=self.real_polynomial(a)
        return dict(element=a,polynomial=pol,certificate=self.poly.chain(self.p,pol))
    def decide(self,q,index):
        return dict(interval_index=index,**self.poly.decide(q['certificate'],self.intervals[index]))
    def evaluate(self,a,ideal_norm,cap):
        started=time.monotonic();big=self.big;a=tuple(vec(z) for z in a);norm=F(ideal_norm)
        assert norm>0 and cap>0 and len(a)==4 and any(z!=self.f.zero for z in a)
        beta=big.scale(big.total(big.mul(embed(z,self.n),fpow(big,big.w,-r)) for r,z in enumerate(a)),F(1,4))
        trace_values=[]
        for r in range(4):
            z=big.mul(beta,fpow(big,big.w,r));trace=tuple(4*x for x in z[::4]);assert trace==a[r];trace_values.append(trace)
        u=big.scale(big.mul(big.mul(beta,big.conj(beta)),self.cinv),4)
        assert big.conj(u)==u and u!=big.zero
        queries=[self.query(big.sub(u,auto(u,pow(self.tau,t,2*self.n)))) for t in (1,2,3)]
        comparisons=[];selected=[];product=big.one
        for exponent in range(1,self.d,2):
            incumbent=0
            for challenger in range(1,4):
                difference=(challenger-incumbent)%4;assert difference in (1,2,3)
                embedding=exponent*pow(self.tau,incumbent,2*self.n)%(2*self.n)
                real_exponent=min(embedding,2*self.n-embedding);index=(real_exponent-1)//2
                decision=self.decide(queries[difference-1],index);old=incumbent
                if decision['sign']<0:incumbent=challenger
                comparisons.append(dict(base_exponent=exponent,incumbent_before=old,challenger=challenger,
                    difference=difference,embedding_exponent=embedding,real_exponent=real_exponent,
                    decision=decision,incumbent_after=incumbent))
            embedding=exponent*pow(self.tau,incumbent,2*self.n)%(2*self.n)
            value=auto(u,embedding);product=big.mul(product,value)
            selected.append(dict(base_exponent=exponent,winner=incumbent,embedding_exponent=embedding,
                                 real_exponent=min(embedding,2*self.n-embedding),selected=value))
        score=big.scale(product,F(cap**self.m,1)/norm)
        gate=big.sub(big.scale(product,cap**self.m),big.scale(big.one,norm));final=self.query(gate)
        final['decision']=self.decide(final,0);sign=final['decision']['sign']
        return dict(coefficients=a,cap=cap,m=self.m,ideal_norm=norm,beta=beta,trace_dual_values=trace_values,u=u,
                    tau_exponent=self.tau,branch_queries=queries,comparisons=comparisons,selected=selected,
                    sharp_max_product=product,reduced_score=score,gate_element=gate,final_query=final,
                    final_sign=sign,accepted=sign<0,status='PASS' if sign<0 else 'REFUSED_FIXED_DIRECTION',
                    seconds=time.monotonic()-started)
    def work(self):return dict(field_calls=dict(self.counts),polynomial_calls=dict(self.poly.counts),
        polynomial_max_observed_numeric_bits=self.poly.max_observed_numeric_bits)
