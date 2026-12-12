"""Exact moments of the rounded bit-column graph lift on signed integer boxes.

Inputs are a matrix H, modulus Q, fixed signed widths, and optional coordinate
intervals (including prefixes). Runtime depends on bit counts, moment order
and selected rows. The large regression uses 2^81 words and a 181-bit modulus.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import comb, prod


def center(value, modulus):
    return (value + modulus//2) % modulus - modulus//2


def compositions(total, slots):
    if slots == 1:
        yield (total,)
    else:
        for first in range(total+1):
            for rest in compositions(total-first, slots-1):
                yield (first,)+rest


def multinomial(parts):
    left = sum(parts)
    value = 1
    for item in parts:
        value *= comb(left,item)
        left -= item
    return value


@cache
def powers_grid(caps):
    return tuple(product(*(range(cap+1) for cap in caps)))


def shifted(moments, step, exponents):
    """Translate all the requested raw monomials without adding a numeric register."""
    result=[]
    for alpha in exponents:
        terms=[(tuple(alpha),1)]
        for i,(a,digit) in enumerate(zip(alpha,step)):
            if not digit or not a:
                continue
            terms=[(beta[:i]+(b,)+beta[i+1:],weight*comb(a,b)*digit**(a-b))
                   for beta,weight in terms for b in range(a+1)]
        result.append(sum(weight*moments[beta] for beta,weight in terms))
    return result


class BitLift:
    def __init__(self,H,Q,widths):
        if Q < 2 or Q%2 or not widths or min(widths)<1:
            raise ValueError("use a positive signed width and an even modulus")
        if not H or any(len(row)!=len(widths) for row in H):
            raise ValueError("H must have one column per free coordinate")
        self.H=tuple(map(tuple,H))
        self.Q=Q
        self.widths=tuple(widths)
        bits=sum(widths)
        self.K=1<<(8*bits-1).bit_length()
        self.columns=[]
        for i,w in enumerate(widths):
            site=[]
            for j in reversed(range(w)):
                digit=-(1<<j) if j==w-1 else 1<<j
                raw=[self.K*row[i]*digit for row in self.H]
                rounded=[(v+Q//2)//Q for v in raw]
                remainders=[v-Q*a for v,a in zip(raw,rounded)]
                assert all(2*abs(r)<=Q for r in remainders)
                site.append((digit,rounded,remainders))
            self.columns.append(site)
        self.cost=Counter()

    def box(self, intervals):
        if len(intervals)!=len(self.widths):
            raise ValueError("one interval is required per signed coordinate")
        for (lo,hi),w in zip(intervals,self.widths):
            if not -(1<<(w-1))<=lo<=hi<(1<<(w-1)):
                raise ValueError("interval exceeds its fixed signed width")
        return tuple(intervals)

    def term(self,intervals,free_powers,row_powers):
        fs=[i for i,p in enumerate(free_powers) if p]
        rs=[i for i,p in enumerate(row_powers) if p]
        exponents=tuple(2*free_powers[i] for i in fs)+tuple(2*row_powers[i] for i in rs)
        grid=powers_grid(exponents)
        zero_mom={alpha:int(not any(alpha)) for alpha in grid}
        dp={(0,)*len(rs):zero_mom}
        for i,((lo,hi),w) in enumerate(zip(intervals,self.widths)):
            # Ordered unsigned bits of x+2^(w-1) permit a two-flag interval DP.
            lo+=1<<(w-1)
            hi+=1<<(w-1)
            dp={(a,True,True):mom for a,mom in dp.items()}
            for pos,(digit,A,R) in enumerate(self.columns[i]):
                j=w-1-pos
                first=(lo>>j)&1
                last=(hi>>j)&1
                step=tuple(digit if f==i else 0 for f in fs)+tuple(R[r] for r in rs)
                nxt={}
                for (a,at_lo,at_hi),mom in dp.items():
                    for bit in range(first if at_lo else 0,(last if at_hi else 1)+1):
                        active=1-bit if pos==0 else bit
                        residues=tuple((old+active*A[r])%self.K for old,r in zip(a,rs))
                        key=residues,at_lo and bit==first,at_hi and bit==last
                        new=nxt.setdefault(key,dict.fromkeys(grid,0))
                        vals=shifted(mom,step,grid) if active else [mom[alpha] for alpha in grid]
                        for alpha,val in zip(grid,vals):
                            new[alpha]+=val
                        self.cost["bit_transitions"]+=1
                dp=nxt
                self.cost["peak_states"]=max(self.cost["peak_states"],len(dp))
            merged={}
            for (a,_,_),values in dp.items():
                out=merged.setdefault(a,dict.fromkeys(grid,0))
                for alpha,val in values.items():
                    out[alpha]+=val
            dp=merged
        total=0
        for a,mom in dp.items():
            offset=(0,)*len(fs)+tuple(self.Q*center(v,self.K) for v in a)
            total+=shifted(mom,offset,[exponents])[0]
        den=self.K**sum(exponents[len(fs):])
        value,rem=divmod(total,den)
        assert rem==0
        return value

    def moment(self,intervals,j):
        intervals=self.box(intervals)
        if j<0:
            raise ValueError("moment degree must be nonnegative")
        n=len(self.widths)
        return sum(multinomial(parts)*self.term(intervals,parts[:n],parts[n:])
                   for parts in compositions(j,n+len(self.H)))

    def point(self,x):
        a=[0]*len(self.H)
        raw=[0]*len(self.H)
        for val,w,cols in zip(x,self.widths,self.columns):
            assert -(1<<(w-1))<=val<(1<<(w-1))
            for i,(_,A,R) in enumerate(cols):
                if (val>>(w-1-i))&1:
                    for r in range(len(self.H)):
                        a[r]+=A[r]
                        raw[r]+=R[r]
        numerators=[self.Q*center(v,self.K)+r for v,r in zip(a,raw)]
        assert all(v%self.K==0 for v in numerators)
        return tuple(v//self.K for v in numerators)


def progression_sum(lo,hi,parity,degree,function):
    """Sum a polynomial on one parity progression using degree+1 evaluations."""
    start=lo+(parity-lo)%2
    count=(hi-start)//2+1
    if count<=0:
        return 0
    row=[function(start+2*i) for i in range(degree+1)]
    total=0
    for i in range(degree+1):
        total+=row[0]*comb(count,i+1)
        row=[v-u for u,v in zip(row,row[1:])]
    return total


def small_check(Q):
    a=Q//3+1
    b=Q//7+5
    H=((a,1-a),(b,-2-b))
    lift=BitLift(H,Q,(4,3))
    box=((-3,4),(-2,3))
    direct=[0]*4
    low=0
    for x in product(*(range(lo,hi+1) for lo,hi in box)):
        y=lift.point(x)
        real=tuple(center(sum(h*z for h,z in zip(row,x)),Q) for row in H)
        assert all((v-u)%Q==0 and 16*abs(v)<=9*Q for v,u in zip(y,real))
        assert sum(t*t for t in real)<=sum(t*t for t in y)
        if sum(t*t for t in x+real)<(Q//4)**2:
            assert real==y
            low+=1
        e=sum(t*t for t in x+y)
        direct=[v+e**j for j,v in enumerate(direct)]
    assert low>1
    for j,value in enumerate(direct):
        assert lift.moment(box,j)==value
        assert lift.moment(((-3,-1),box[1]),j)+lift.moment(((0,4),box[1]),j)==value
    print(f"dense H: {prod(hi-lo+1 for lo,hi in box)} words, {low} low lifts, "
          f"K={lift.K}, orders 0..3 and fixed-width prefixes verified, {dict(lift.cost)}")


def huge_check(Q):
    width=81
    lo,hi=-(1<<(width-1)),(1<<(width-1))-1
    lift=BitLift(((Q//2+1,),),Q,(width,))
    # At every nonnegative bit weight the residual is K times its signed
    # place. Only the unit place changes A modulo K, by K/2 on odd inputs.
    for j,(place,A,R) in enumerate(lift.columns[0]):
        assert R==[lift.K*place]
        assert A[0]%lift.K==(lift.K//2 if j==width-1 else 0)
    probes=(lo,lo+1,-1,0,1,hi-1,hi)
    assert all(lift.point((x,))==(x-(Q//2)*(x%2),) for x in probes)
    assert lift.point((-1,))[0] != center(-(Q//2+1),Q)
    answers=[]
    for j in range(4):
        expected=sum(progression_sum(lo,hi,p,2*j,
                         lambda x:(x*x+(x-(Q//2)*p)**2)**j) for p in range(2))
        value=lift.moment(((lo,hi),),j)
        assert value==expected
        assert lift.moment(((lo,-1),),j)+lift.moment(((0,hi),),j)==value
        answers.append(value.bit_length())
    print(f"unscanned signed box: {hi-lo+1} words, Q_bits={Q.bit_length()}, "
          f"K={lift.K}, moment bit lengths {answers}, {dict(lift.cost)}; "
          "all moments and both sign prefixes agree with finite differences")


if __name__=="__main__":
    modulus=1<<180
    small_check(modulus)
    huge_check(modulus)
