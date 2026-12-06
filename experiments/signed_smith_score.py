"""Signed prefix search on the original native ideal (4,17,2).

All chart signs, Fourier supports, score matrices and direction choices precede
the independent original-lattice reference enumeration. Uses numpy and flint.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt

import numpy as np
from flint import acb, arb, ctx
from joint_orthant_state import ChildEnvelope


N, P, OMEGA = 4, 17, 2
INCUMBENT = (4,0,-1,0)
T = sum(x*x for x in INCUMBENT)
ENV = ChildEnvelope(N,T)
QMAX = 4*ENV.h
CHARTS = tuple(product(range(N),(-1,1)))
POWERS = tuple(1<<j for j in range(P.bit_length()))
CENTER = 1 << ((QMAX+2*(T+1)*len(POWERS)).bit_length()-1)
DEN = 2*CENTER


def residue(x):
    return sum(t*pow(OMEGA,j,P) for j,t in enumerate(x)) % P


def signs(j,i,s):
    return (s,s) if j==i else ((-1,1) if j<i else (1,-1))


@cache
def phase(k):
    return (acb(2*k)/P).exp_pi_i()


def times(a,b):
    c=Counter()
    for i,v in a.items():
        for j,w in b.items():
            c[(i+j)%P] += v*w
    return {i:v for i,v in c.items() if v}


@cache
def basis(q,max_degree):
    # S=q+(T+1)D. A=2(S-CENTER) is an integer group-ring polynomial.
    a=Counter({0:2*(q-CENTER+(T+1)*len(POWERS))})
    for v in POWERS:
        a[v%P] -= T+1
        a[-v%P] -= T+1
    polynomials=[{0:1},dict(a)]
    for degree in range(2,max_degree+1):
        c=Counter({i:2*v for i,v in times(a,polynomials[-1]).items()})
        for i,v in polynomials[-2].items():
            c[i] -= DEN*DEN*v
        polynomials.append({i:v for i,v in c.items() if v})
    return polynomials


class Price:
    def __init__(self,max_degree):
        self.max_degree = max_degree
        self.calls = 0
        self.transitions = 0
        self.support = sorted(set().union(
            *(p.keys() for q in range(1,QMAX+1) for p in basis(q,max_degree))))

    @cache
    def transform(self, chart, prefix, frequency):
        pivot,orientation=chart
        dp={(0,0,0):acb(1)}
        bound=isqrt(ENV.h)
        for j in range(N):
            left,right=signs(j,pivot,orientation)
            choices=[]
            for a,b in product(range(bound+1),repeat=2):
                s=left*a+right*b
                if (j==pivot and not(a+b)) or (j<len(prefix) and s!=prefix[j]):
                    continue
                choices.append((a*a,b*b,s*s,phase(frequency*s*pow(OMEGA,j,P)%P)))
            nxt=defaultdict(acb)
            for (ql,qr,q),v in dp.items():
                for al,br,delta,unit in choices:
                    if ql+al<=ENV.h and qr+br<=ENV.h:
                        nxt[ql+al,qr+br,q+delta] += v*unit
                        self.transitions += 1
            dp=nxt
        hist=defaultdict(arb)
        for (_,_,q),v in dp.items():
            hist[q] += v.real
        self.calls+=1
        return hist

    def aggregate(self,charts,prefix):
        out=defaultdict(arb)
        for f in self.support:
            for chart in charts:
                for q,v in self.transform(chart,prefix,f).items():
                    out[q,f] += v
        return out

    def moments(self,charts,prefix):
        transform=self.aggregate(charts,prefix)
        values=[arb(0) for _ in range(self.max_degree+1)]
        for q in {q for q,_ in transform}:
            for j,b in enumerate(basis(q,self.max_degree)):
                values[j] += sum(v*transform.get((q,f),0) for f,v in b.items())
        return [mass/DEN**j for j,mass in enumerate(values)]


def signed_gram(moments,e,k):
    c=CENTER
    # 4 times the signed moment of each Chebyshev basis polynomial.
    raw=[(4-4*(c-e)**2-2*c*c)*moments[j]
         -4*c*(c-e)*(moments[j+1]+moments[abs(j-1)])
         -c*c*(moments[j+2]+moments[abs(j-2)]) for j in range(2*k+1)]
    return [[(raw[i+j]+raw[abs(i-j)])/8 for j in range(k+1)] for i in range(k+1)]


def direction(moments,e,k):
    gram=signed_gram(moments,e,k)
    matrix=np.array([[float(a) for a in row] for row in gram])
    values,vectors=np.linalg.eigh(matrix)
    if values[-1]<=0:
        return None
    vec=[round(w*(1<<24)) for w in vectors[:,-1]]
    den=1<<24
    val=sum(vec[i]*vec[j]*gram[i][j] for i in range(k+1) for j in range(k+1))/den**2
    return (vec,den,val) if val>0 else None


def exclusion(moments,e,k):
    # Every physical native of cost e has synthetic score exactly e.
    # On these words the rational test polynomial has exactly unit value.
    gram=[[(moments[i+j]+moments[abs(i-j)])/2 for i in range(k+1)] for j in range(k+1)]
    point = Fraction(e-CENTER,CENTER)
    vals=[Fraction(1),point]
    for _ in range(2,k+1):
        vals.append(2*point*vals[-1]-vals[-2])
    vals=vals[:k+1]
    numeric=np.array([[float(v) for v in row] for row in gram])
    ridge=max(float(np.trace(numeric)),1)*1e-14/(k+1)
    coef = np.linalg.solve(numeric+ridge*np.eye(k+1),[float(v) for v in vals])
    coef /= max(abs(coef))
    nums = [round(t*(1<<32)) for t in coef]
    calibration = sum(v*c for v,c in zip(vals,nums))
    if not calibration:
        return None
    norm=sum(nums[i]*nums[j]*gram[i][j]
             for i in range(k+1) for j in range(k+1))
    norm *= (arb(calibration.denominator)/calibration.numerator)**2
    return norm if norm < 2*N else None


def signed_mass(moments,e,vec,den):
    matrix=signed_gram(moments,e,len(vec)-1)
    return sum(vec[i]*vec[j]*matrix[i][j]
               for i in range(len(vec)) for j in range(len(vec)))/den**2


def run():
    assert residue(INCUMBENT)==0 and QMAX+2*(T+1)*len(POWERS)<=2*CENTER
    # Normalize and test every proposed energy in the same full chart mixture.
    degree_cap=32
    price=Price(2*degree_cap+2)
    moments=price.moments(CHARTS,())
    peak_before_expansion=max(len(basis(q,1)[1]) for q in range(1,QMAX+1))
    print(f"input n={N},p={P},omega={OMEGA}, incumbent {T}; "
          f"score Fourier support {peak_before_expansion}, maximum pooled support "
          f"{len(price.support)}; {price.calls} chart-frequency transfers before selection")
    hit=None
    for e in range(1,T+1):
        for k in range(degree_cap+1):
            out=direction(moments,e,k)
            if out:
                hit=e,k,out
                break
        if hit:
            break
    assert hit
    e,k,(vec,den,weight)=hit
    cuts = {}
    for b in range(1,e):
        for degree in range(degree_cap+1):
            upper=exclusion(moments,b,degree)
            if upper is not None:
                cuts[b] = (degree,round(float(upper),8))
                break
    assert set(cuts)==set(range(1,e))
    print(f"pre-audit lower-shell exclusions (degree, upper mass vs {2*N}): {cuts}")
    input_calls=price.calls
    input_transitions=price.transitions
    root_children=[]
    for chart in CHARTS:
        cm=price.moments((chart,),())
        root_children.append(signed_mass(cm,e,vec,den))
    assert sum(root_children,arb(0)).overlaps(weight)
    chart=next(ch for ch,mass in zip(CHARTS,root_children) if mass>0)
    prefix=()
    steps=[]
    negative_prefixes=0
    child_budget=2*isqrt(ENV.h)
    for _ in range(N):
        parts=[]
        for digit in range(-child_budget,child_budget+1):
            candidate=prefix+(digit,)
            mm=price.moments((chart,),candidate)
            parts.append((digit,signed_mass(mm,e,vec,den)))
        parent=signed_mass(price.moments((chart,),prefix),e,vec,den)
        assert sum((w for _,w in parts),arb(0)).overlaps(parent) and parent>0
        negative_prefixes += sum(w<0 for _,w in parts)
        digit=next(d for d,w in parts if w>0)
        prefix += (digit,)
        steps.append(digit)
    assert residue(prefix)==0 and sum(v*v for v in prefix)==e
    print(f"positive signed price {weight}, energy {e}, first degree {k}, chart {chart}, "
          f"word {steps}; root transitions {input_transitions}, "
          f"additional chart-frequency transfers {price.calls-input_calls}, "
          f"negative digit siblings {negative_prefixes}")
    # Separate audit uses neither signed search nor the same digit DP.
    width=isqrt(T)
    native=[x for x in product(range(-width,width+1),repeat=N)
            if any(x) and residue(x)==0 and sum(t*t for t in x)<=T]
    mu=min(sum(t*t for t in x) for x in native)
    assert mu==e
    ordinary=[a for a in product(range(isqrt(ENV.h)+1),repeat=N)
              if sum(t*t for t in a)<=ENV.h]
    score_counts=Counter()
    for i,s in CHARTS:
        for a,b in product(ordinary,repeat=2):
            if not a[i]+b[i]:
                continue
            x=tuple(t*u+w*v for j,(u,v) in enumerate(zip(a,b))
                    for t,w in [signs(j,i,s)])
            score_counts[sum(t*t for t in x),residue(x)] += 1
    direct=arb(0)
    for (q,r),count in score_counts.items():
        defect=sum(1-phase((g*r)%P).real for g in POWERS)
        score=q+(T+1)*defect
        z=(score-CENTER)/CENTER
        cheb=[arb(1),z]
        for _ in range(2,k+1):
            cheb.append(2*z*cheb[-1]-cheb[-2])
        amplitude=sum(v*t for v,t in zip(vec,cheb))/den
        direct += count*(1-(score-e)**2)*amplitude**2
    assert direct.overlaps(weight)
    print(f"independent signed sum and minimum {mu} verified on "
          f"{sum(score_counts.values())} ordinary chart trials")


if __name__=="__main__":
    ctx.prec=512
    run()
