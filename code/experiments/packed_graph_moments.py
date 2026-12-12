"""Integer moments of a packed graph residual over physical and wrap boxes.

Every transfer uses signed-interval power sums. The exhaustive check is limited
to the Q=8 regression. The Q=2^180 test has active wraps and checks its first
two moments by independent symmetry formulas without enumerating its boxes.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, isqrt, prod


@cache
def power_sums(lo, hi, top):
    """Sum z^j on [lo,hi] by endpoint telescoping, for 0 <= j <= top."""
    if lo > hi:
        return (0,)*(top+1)
    out=[]
    for j in range(top+1):
        num=(hi+1)**(j+1)-lo**(j+1)
        num-=sum(comb(j+1,t)*out[t] for t in range(j))
        val,rem=divmod(num,j+1)
        assert rem==0
        out.append(val)
    return tuple(out)


def linear_range(row, intervals):
    pairs=[(co*lo,co*hi) for co,(lo,hi) in zip(row,intervals)]
    return sum(min(z) for z in pairs),sum(max(z) for z in pairs)


class PackedGraph:
    def __init__(self, H, Q, threshold, free_box, error_box):
        self.H=tuple(map(tuple,H))
        self.Q=Q
        self.threshold=threshold
        self.n=len(free_box)
        self.m=len(error_box)
        if Q<=0 or threshold<0 or not self.n or len(H)!=self.m or not self.m:
            raise ValueError("invalid dimensions, modulus or threshold")
        if any(len(row)!=self.n for row in H) or any(lo>hi for lo,hi in (*free_box,*error_box)):
            raise ValueError("invalid matrix or physical interval")
        wraps=[]
        residual_bound=0
        for row,(low,high) in zip(H,error_box):
            hx_lo,hx_hi=linear_range(row,free_box)
            raw_lo,raw_hi=low-hx_hi,high-hx_lo
            lo,hi=-((-raw_lo)//Q),raw_hi//Q
            wraps.append((lo,hi))
            residual_bound=max(residual_bound,abs(raw_lo-Q*hi),abs(raw_hi-Q*lo))
        self.wraps=tuple(wraps)
        self.box=tuple(free_box)+tuple(error_box)+self.wraps
        self.bound=residual_bound
        self.radix=2*residual_bound+3
        places=[self.radix**j for j in range(self.m)]
        self.coefficients=tuple(-sum(place*row[i] for place,row in zip(places,H))
                                for i in range(self.n))+tuple(places)+tuple(-Q*p for p in places)
        self.physical=self.n+self.m
        self.work=Counter()

    def point(self, digits):
        x=digits[:self.n]
        e=digits[self.n:self.physical]
        wraps=digits[self.physical:]
        actual=tuple(v-sum(t*h for t,h in zip(x,row))-self.Q*w
                     for v,row,w in zip(e,self.H,wraps))
        packed=sum(c*z for c,z in zip(self.coefficients,digits))
        assert packed==sum(t*self.radix**j for j,t in enumerate(actual))
        assert max(map(abs,actual))<=self.bound and (not packed)==(not any(actual))
        ordinary=sum(z*z for z in x+e)
        return ordinary,packed,actual

    def interval_update(self,old,lam,interval,physical,k):
        totals=power_sums(*interval,2*k)
        new={}
        for a,b in old:
            total=0
            for i in range(0 if physical else a,a+1):
                factor=comb(a,i)
                for j in range(b+1):
                    total+=factor*comb(b,j)*old[i,j]*lam**(b-j)*totals[2*(a-i)+b-j]
                    self.work["mixed_binomial_terms"]+=1
            new[a,b]=total
        self.work["coordinate_passes"]+=1
        self.work["peak_monomials"]=max(self.work["peak_monomials"],len(new))
        return new

    def finish(self,old,k):
        return tuple(sum(comb(s,a)*(self.threshold+1)**(s-a)*old[a,2*(s-a)]
                         for a in range(s+1)) for s in range(k+1))

    def box_moments(self, intervals, k):
        old={(a,b):int(a==b==0) for a in range(k+1) for b in range(2*k-2*a+1)}
        for coord,(lam,interval) in enumerate(zip(self.coefficients,intervals)):
            old=self.interval_update(old,lam,interval,coord<self.physical,k)
        return self.finish(old,k)

    def moments(self, k, restriction=()):
        if k<0 or len(restriction)>len(self.box):
            raise ValueError("invalid degree or prefix")
        intervals=list(self.box)
        for i,(lo,hi) in enumerate(restriction):
            left,right=intervals[i]
            intervals[i]=max(lo,left),min(hi,right)
        # Keep the original wrap bounds, radix, and coefficients across prefixes.
        if any(lo>hi for lo,hi in intervals):
            return (0,)*(k+1)
        full=self.box_moments(intervals,k)
        if any(not lo<=0<=hi for lo,hi in intervals[:self.n]):
            return full
        zero=self.box_moments([(0,0)]*self.n+intervals[self.n:],k)
        return tuple(x-y for x,y in zip(full,zero))


class BitPackedGraph(PackedGraph):
    """Use fixed signed free bits, with each H column reduced at its bit place."""
    def __init__(self,H,Q,threshold,free_box,error_box,widths):
        super().__init__(H,Q,threshold,free_box,error_box)
        if len(widths)!=self.n or any(w<1 or not -(1<<(w-1))<=lo<=hi<(1<<(w-1))
                                      for w,(lo,hi) in zip(widths,free_box)):
            raise ValueError("box does not fit the fixed signed widths")
        if any(2*max(abs(lo),abs(hi))>=Q for lo,hi in error_box):
            raise ValueError("each physical error must have magnitude < Q/2")
        self.widths=tuple(widths)
        L=sum(widths)
        bound=max(max(-lo,hi) for lo,hi in error_box)+L*(Q//2)+Q*(L//2)
        self.radix=2*bound+3
        self.wraps=tuple((-(L//2),L//2) for _ in H)
        self.box=tuple(free_box)+tuple(error_box)+self.wraps
        self.bound=bound
        self.bit_places=[]
        places=[self.radix**r for r in range(self.m)]
        for i,w in enumerate(widths):
            cols=[]
            for j in reversed(range(w)):
                v=-(1<<j) if j==w-1 else 1<<j
                cs=tuple((row[i]*v+Q//2)%Q-Q//2 for row in H)
                cols.append((v,-sum(c*z for c,z in zip(cs,places)),cs))
            self.bit_places.append(tuple(cols))
        self.tail_lams=tuple(places)+tuple(-Q*z for z in places)

    def point(self,digits):
        x,e,w=digits[:self.n],digits[self.n:self.physical],digits[self.physical:]
        local=[0]*self.m
        for val,cols in zip(x,self.bit_places):
            for j,(_,_,cs) in enumerate(reversed(cols)):
                if (val>>j)&1:
                    local=[z+c for z,c in zip(local,cs)]
        residual=tuple(v-z-self.Q*t for v,z,t in zip(e,local,w))
        packed=sum(t*self.radix**j for j,t in enumerate(residual))
        assert all(abs(t)<=self.bound for t in residual)
        assert (not packed)==(not any(residual))
        return sum(t*t for t in x+e),packed,residual

    def box_moments(self,intervals,k):
        old={(a,b):int(a==b==0) for a in range(k+1) for b in range(2*k-2*a+1)}
        triples=[(a,b,c) for a,b in old for c in range(2*k-2*a-b+1)]
        for i,(lo,hi) in enumerate(intervals[:self.n]):
            width=self.widths[i]
            lo+=1<<(width-1)
            hi+=1<<(width-1)
            dp={(True,True):{(a,b,c):old[a,b] if c==0 else 0 for a,b,c in triples}}
            for pos,(v,lam,_) in enumerate(self.bit_places[i]):
                j=width-1-pos
                first,last=(lo>>j)&1,(hi>>j)&1
                nxt={}
                vp=[v**j for j in range(2*k+1)]
                lp=[lam**j for j in range(2*k+1)]
                for (at_lo,at_hi),table in dp.items():
                    for bit in range(first if at_lo else 0,(last if at_hi else 1)+1):
                        active=1-bit if not pos else bit
                        key=at_lo and bit==first,at_hi and bit==last
                        target=nxt.setdefault(key,dict.fromkeys(triples,0))
                        if not active:
                            for idx,z in table.items():
                                target[idx]+=z
                        else:
                            for a,b,c in triples:
                                target[a,b,c]+=sum(comb(b,t)*lp[b-t]*comb(c,u)*vp[c-u]*table[a,t,u]
                                                   for t in range(b+1) for u in range(c+1))
                                self.work["bit_binomial_terms"]+=(b+1)*(c+1)
                        self.work["flag_transitions"]+=1
                dp=nxt
                self.work["peak_flag_states"]=max(self.work["peak_flag_states"],len(dp))
            old={(a,b):sum(comb(a,j)*tab[j,b,2*(a-j)] for tab in dp.values()
                           for j in range(a+1)) for a,b in old}
        self.work["peak_triples"]=max(self.work["peak_triples"],len(triples))
        for i,(lam,interval) in enumerate(zip(self.tail_lams,intervals[self.n:])):
            old=self.interval_update(old,lam,interval,i<self.m,k)
        return self.finish(old,k)


def small_check():
    Q,T=8,15
    H=((5,-2),(2,5))
    side=(-isqrt(T),isqrt(T))
    graph=PackedGraph(H,Q,T,[side]*2,[side]*2)
    degree=4
    totals=[0]*(degree+1)
    negative=totals.copy()
    low=Counter()
    nonzero_wrap_hits=0
    for digits in product(*(range(lo,hi+1) for lo,hi in graph.box)):
        if not any(digits[:2]):
            continue
        ordinary,packed,residual=graph.point(digits)
        score=ordinary+(T+1)*packed**2
        for j in range(degree+1):
            val=score**j
            totals[j]+=val
            if digits[0]<0:
                negative[j]+=val
        assert (score<=T)==(not any(residual) and ordinary<=T)
        if score<=T:
            low[score]+=1
            nonzero_wrap_hits+=any(digits[4:])
    observed=graph.moments(degree)
    baseline=dict(graph.work)
    left=graph.moments(degree,[(side[0],-1)])
    right=graph.moments(degree,[(0,side[1])])
    assert observed==tuple(totals) and left==tuple(negative)
    assert tuple(a+b for a,b in zip(left,right))==observed
    assert low and nonzero_wrap_hits
    # Independent original graph minimum from the centered error.
    true=[]
    for x in product(range(side[0],side[1]+1),repeat=2):
        if any(x):
            e=tuple((sum(z*h for z,h in zip(x,row))+Q//2)%Q-Q//2 for row in H)
            true.append(sum(z*z for z in x+e))
    assert min(true)==min(low)
    print(f"small mixed graph: Q={Q}, T={T}, radix={graph.radix}, wraps={graph.wraps}, "
          f"original minimum {min(low)}, low word counts {dict(sorted(low.items()))}, "
          f"low trials using nonzero wraps {nonzero_wrap_hits}, {totals[0]} trials audited; "
          f"root work {baseline}, total with signed prefix checks {dict(graph.work)}")


def analytic_first_two(graph, intervals):
    """Independent box mean and second moment of a linear form at symmetry."""
    radii=[]
    for lo,hi in intervals:
        assert lo==-hi
        radii.append(hi)
    count=prod(2*r+1 for r in radii)
    nq=na=0
    for i,(r,lam) in enumerate(zip(radii,graph.coefficients)):
        # For a uniform signed integer on [-r,r], E[z]=0, E[z²]=r(r+1)/3.
        if i<graph.physical:
            nq+=r*(r+1)
        na+=lam*lam*r*(r+1)
    total=Fraction(count*(nq+(graph.threshold+1)*na),3)
    assert total.denominator==1
    return count,int(total)


def large_check():
    Q=1<<180
    a,b=Q//2+1,Q//4+2
    H=((a,-b),(b,a))
    edge=1<<70
    box=[(-edge,edge)]*2
    T=edge*edge
    graph=PackedGraph(H,Q,T,box,box)
    assert min(hi-lo+1 for lo,hi in graph.wraps)>1<<69
    # A low native graph word uses both physical wrap components.
    ordinary,packed,_=graph.point((4,0,4,8,-2,-1))
    assert ordinary==96 and packed==0 and Q*Q>4*T
    degree=5
    root=graph.moments(degree)
    baseline=dict(graph.work)
    whole=analytic_first_two(graph,graph.box)
    zero=analytic_first_two(graph,[(0,0)]*2+list(graph.box[2:]))
    assert root[:2]==tuple(x-y for x,y in zip(whole,zero))
    negative=graph.moments(degree,[(-edge,-1)])
    other=graph.moments(degree,[(0,edge)])
    assert root==tuple(l+r for l,r in zip(negative,other))
    print(f"unscanned dense graph: Q bits {Q.bit_length()}, T bits {T.bit_length()}, "
          f"physical widths {2*edge+1}, wrap widths {[hi-lo+1 for lo,hi in graph.wraps]}, "
          f"radix bits {graph.radix.bit_length()}, input low word cost {ordinary}, "
          f"moment bit lengths {[v.bit_length() for v in root]}, "
          f"root work {baseline}, total with signed prefix checks {dict(graph.work)}; "
          "analytic moments 0,1 match")


def bit_checks():
    # Against direct packed scores, including prefixes, on a small native graph.
    small=BitPackedGraph(((5,-2),(2,5)),8,15,[(-3,3)]*2,[(-3,3)]*2,(3,3))
    references=[[0]*4 for _ in range(2)]
    low=Counter()
    for digits in product(*(range(lo,hi+1) for lo,hi in small.box)):
        if not any(digits[:2]):
            continue
        ordinary,packed,_=small.point(digits)
        score=ordinary+(small.threshold+1)*packed**2
        idx=int(digits[0]<0)
        for j in range(4):
            references[idx][j]+=score**j
        if score<=small.threshold:
            x=digits[:2]
            err=tuple((sum(h*t for h,t in zip(row,x))+4)%8-4 for row in small.H)
            assert digits[2:4]==err and ordinary==score
            low[score]+=1
    neg=small.moments(3,[(-3,-1)])
    pos=small.moments(3,[(0,3)])
    assert neg==tuple(references[1]) and pos==tuple(references[0])
    assert small.moments(3)==tuple(x+y for x,y in zip(neg,pos))
    assert low=={6:4,12:8,14:8}
    print(f"bitwise packed: direct small hist and degree-three prefixes verified, "
          f"low word counts {dict(sorted(low.items()))}")

    # Uniform full signed binary expansions make the underlying bits independent.
    # The packed residual is linear in them; its expected square uses the
    # mean and variance, without enumerating the exponentially large free box.
    Q=1<<180
    H=((Q//2+1,-(Q//4+2)),(Q//4+2,Q//2+1))
    width=71
    D=1<<(width-1)
    high=BitPackedGraph(H,Q,D*D,[(-D,D-1)]*2,[(-D,D)]*2,(width,width))
    vals=high.moments(2)
    root_cost=dict(high.work)
    free_size=1<<(width*high.n)
    tail_sizes=[hi-lo+1 for lo,hi in high.box[high.n:]]
    tail_size=prod(tail_sizes)
    free_lams=[lam for row in high.bit_places for _,lam,_ in row]
    mean=Fraction(sum(free_lams),2)
    var=Fraction(sum(c*c for c in free_lams),4)
    tail_var=sum(Fraction(lam**2*hi*(hi+1),3)
                 for lam,(_,hi) in zip(high.tail_lams,high.box[high.n:]))
    free_energy=high.n*Fraction(2*D**2+1,6)
    err_energy=high.m*Fraction(D*(D+1),3)
    baseline=free_size*tail_size*(free_energy+err_energy+(high.threshold+1)*(mean**2+var+tail_var))
    subtract=tail_size*(err_energy+(high.threshold+1)*tail_var)
    assert vals[:2]==((free_size-1)*tail_size,baseline-subtract)
    assert vals==tuple(x+y for x,y in zip(high.moments(2,[(-D,-1)]),high.moments(2,[(0,D-1)])))
    print(f"bitwise unscanned dense graph: free width {2*D}, L={sum(high.widths)}, "
          f"wrap widths {[hi-lo+1 for lo,hi in high.wraps]}, "
          f"root work {root_cost}; analytic moments 0,1 and degree-two signed prefixes agree")


if __name__=="__main__":
    small_check()
    large_check()
    bit_checks()
