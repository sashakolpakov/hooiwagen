"""A lower count of signed rotation orbits inside the same squared packing ceiling."""
from fractions import Fraction as F
from functools import lru_cache
import math
import sys
from verify import D,Poly,R,read,polynomial,signs,official_digest,bound


@lru_cache(None)
def magnitudes(nonzero,energy):
    if not nonzero:return int(energy==0)
    if energy<nonzero:return 0
    return sum(magnitudes(nonzero-1,energy-a*a) for a in range(1,math.isqrt(energy)+1))


def angular_upper(f):
    poly=(f/f(1))(Poly([-1,2]));m=poly.degree()
    coeff=[F(int(poly[i].p),int(poly[i].q))/math.comb(m,i) for i in range(m+1)]
    scale=math.lcm(*(x.denominator for x in coeff))
    scaled=[int(x*scale) for x in coeff]
    bins=[[sum(math.comb(j,i)*scaled[i] for i in range(j+1)) for j in range(m+1)]]
    for step in range(8):
        halves=[]
        for row in bins:
            left=[];right=[]
            for j in range(m+1):
                left.append(row[0]<<(m-j));right.append(row[-1]<<(m-j))
                row=[a+b for a,b in zip(row,row[1:])]
            halves.extend((left,list(reversed(right))))
        bins=halves;scale<<=m
    return [max(F(0),min(F(1),F(max(row),scale))) for row in bins]


def lower_pi():
    def atan_bounds(v):
        s=sum((F((-1)**j,(2*j+1)*v**(2*j+1)) for j in range(100)),F(0))
        return s,s+F(1,201*v**201)
    a,_=atan_bounds(5);_,b=atan_bounds(239)
    return F(int((16*a-4*b)*(1<<180)),1<<180)


def check(n):
    doc=read(D/f'certificate-{n}.json')
    H=F(doc['H']);ratio=F(doc['harmonic_ratio']);pi=lower_pi()
    g,b,f=polynomial(n,doc,list(map(R,doc['weights'])))
    signs(n,g,b,f,R(doc['H']),doc)
    E=angular_upper(f)
    for case in doc['cases']:
        s=case['seed'];P=official_digest(n,s,case)
        B=1+bound(n,P,R(doc['H']),R(doc['harmonic_ratio']))
        assert B-1==case['squared_ceiling']
        h,r,claim=case['population'];r=F(r);m=n//2
        gap=(pi*B/(2*(1-H)))**m/(math.factorial(m)*P*ratio)-1
        assert gap>0
        a2=(1-H)*F(h+1,2*B)
        ratio_vol=F(4**m,math.comb(n,m))/pi
        lens2=min((1-a2)**n, (2*ratio_vol/(n+1))**2*(1-a2)**(n+1)/a2)
        den=1<<160
        lens=F(math.isqrt(math.ceil(den**2*lens2))+1,den)
        assert lens*lens>lens2
        lo=max(F(-1),1-(1-H)/r**2);hi=min(F(1),1-2*a2+(1-r)**2/2)
        # Include both end cells at dyadic boundaries.
        cells=[v for j,v in enumerate(E) if F(j-127,128)>=lo and F(j-128,128)<=hi]
        overlap=min(lens,2*r**n+lens*max(cells))
        dense=math.floor(gap/(2*n*overlap))+1
        total=0
        for k in range(1,19):
            if k*h>=B:continue
            for support in range(1,k+1):
                total+=2*math.comb(n,support)*magnitudes(support,k)*math.ceil(F(2**(support-1)*(B-k*h),B-h))
        sparse=math.ceil(F(total,2*n))
        assert min(sparse,dense)>=claim
        print(n,s,B-1,sparse,dense,claim,2*n*claim,flush=True)


if __name__=='__main__':
    for n in (list(map(int,sys.argv[1:])) or [256,512,1024]):
        check(n)
