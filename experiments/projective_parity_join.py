"""Literal and projective matching of two independently enumerated Gaussian halves.

The second frame is acquired blindly. All comparisons use the same physical
and reading grade caps. No prime check is used when building the child tables.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt

from flint import fmpq_mat, fmpz_mat

from blind_second_frame import nonminimum_anchor, positive_semidefinite, select
from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball
from primitive_frame_pair import integral, multiplication


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def scale(c,x):
    return c*x[0],c*x[1]


def mul(z,w):
    x,y=z
    a,b=w
    return x*a-y*b,x*b+y*a


def norm(z):
    return z[0]**2+z[1]**2


def ratio(z,w):
    q=norm(w)
    a,b=mul(z,(w[0],-w[1]))
    return a,b,q


def divide(z,w):
    a,b,q=ratio(z,w)
    assert a%q==b%q==0
    return a//q,b//q


def canonical_unit(z):
    a,b=z
    return min((a,b),(-b,a),(-a,-b),(b,-a))


def gauss_gcd(z,w):
    while w!=(0,0):
        a,b,q=ratio(z,w)
        quot=((2*a+q)//(2*q),(2*b+q)//(2*q))
        rem=add(z,scale(-1,mul(quot,w)))
        assert norm(rem)<q
        z,w=w,rem
    return canonical_unit(z)


def direction(key):
    z,w=key
    assert norm(z) or norm(w)
    if w==(0,0):
        return (1,0,0)
    a,b,q=ratio(z,w)
    common=gcd(a,b,q)
    return a//common,b//common,q//common


def transported_J(pair,a,b,c):
    """Return b*c times the transported action of X on the even pair over Q(i)."""
    u,up=pair
    return (add(scale(a*c,u),mul((-a*a,b*b),up)),
            add(scale(c*c,u),scale(-a*c,up)))


def gaussian_ball(bound):
    r=isqrt(bound)
    rows=[]
    for x in range(-r,r+1):
        v=isqrt(bound-x*x)
        rows.extend((x,y) for y in range(-v,v+1))
    return rows


def child(side,a,b,c,ycap,zcap):
    # c*u-a*u' = b*Y*v' and b*u'=c*v-a*v'; Y=X²=i in degree four.
    # Both F-linear maps from a child coordinate pair are invertible.
    literal={}
    lines=defaultdict(Counter)
    yr,zr=gaussian_ball(ycap),gaussian_ball(zcap)
    for y in yr:
        for z in zr:
            if not(norm(y) or norm(z)):
                continue
            key=(add(scale(c,y),scale(-a,z)),scale(b,z)) if side=="even" else (
                 scale(b,mul((0,1),z)),add(scale(c,y),scale(-a,z)))
            assert key not in literal
            literal[key]=(y,z)
            lines[direction(key)][norm(y),norm(z)]+=1
    return literal,dict(lines)


def allowance(A,B,ycap):
    G=A.transpose()*A
    H=B.transpose()*B
    for t in range(ycap+1):
        matrix=(t+1)*G-ycap*H
        if matrix.det()>0 and positive_semidefinite(matrix):
            return t
    raise AssertionError("second frame must be contractive")


def price_line(key,a,b,c,p,omega,cap,split_prime):
    # Invert both key maps over Q(i). A common nonzero projection pins the
    # physical F-line, since equality determines the relative scale exactly.
    A=(key[0],key[1])
    B=(key[2],0)
    i=(0,1)
    # Multiply both raw inverses by the same factor c*b*Y.
    even=mul(i,add(scale(b,A),scale(a,B)))
    odd=add(scale(a,A),scale(b,mul(i,B)))
    content=gauss_gcd(even,odd)
    assert content!=(0,0)
    even,odd=divide(even,content),divide(odd,content)
    assert norm(gauss_gcd(even,odd))==1
    def word(k):
        u,v=mul(even,k),mul(odd,k)
        return u[0],v[0],u[1],v[1]
    # Coprimality gives all integral points as Gaussian multiples. The
    # ORIGINAL prime imposes either no condition or the Gaussian prime above p.
    native_base=evaluate(word((1,0)),omega,p)==0
    generator=(1,0) if native_base else split_prime
    base=word(generator)
    assert evaluate(base,omega,p)==0
    least=energy(base)
    assert least==(norm(even)+norm(odd))*(1 if native_base else p)
    scalars=gaussian_ball(cap//least)
    words={word(mul(generator,s)) for s in scalars if s!=(0,0)}
    return least,words,len(scalars)-1


def run(p,cap_margin):
    n=4
    omega={41:3,257:4}[p]
    native=fmpz_mat(native_basis(n,p,omega)).transpose()
    anchor,incumbent=nonminimum_anchor(native)
    ycap=incumbent+cap_margin
    prep=Counter()
    T,choices=select(native,anchor,omega,p,prep)
    adjacent=[t for t in choices if t[0]==1]
    assert adjacent
    _,a,b,c,index,_=adjacent[0]
    alpha=multiplication([a,b,0,0])
    B=integral(c*fmpq_mat(alpha).inv()*fmpq_mat(native))
    zcap=allowance(native,B,ycap)
    even,Le=child("even",a,b,c,ycap,zcap)
    odd,Lo=child("odd",a,b,c,ycap,zcap)
    assert len(even)==len(odd)
    # Without shared key coordinates, the condition is [odd] = [J even].
    # Applying the cleared transport twice gives (b*c)^2 times Y.
    shifted={}
    for key,pair in even.items():
        moved=transported_J(pair,a,b,c)
        assert transported_J(moved,a,b,c)==tuple(mul((0,(b*c)**2),slot) for slot in pair)
        shifted[direction(key)]=direction(moved)
    right={direction(key):direction(pair) for key,pair in odd.items()}
    assert len(set(shifted.values()))==len(Le) and len(set(right.values()))==len(Lo)
    assert {shifted[k] for k in Le.keys() & Lo.keys()}==set(shifted.values()) & set(right.values())
    assert all(shifted[k]==right[k] for k in Le.keys() & Lo.keys())
    print("native",n,p,omega,"full sparse-supplier height",T,"supplier",dict(prep),
          "discovered frame",(a,b,c),"second index",index,"physical and second caps",ycap,zcap)
    print("Gaussian component alphabets",len(gaussian_ball(ycap)),len(gaussian_ball(zcap)),
          "records per child including zero",len(even)+1,"literal keys per nonzero side",len(even),
          "individual projective keys",len(Le),len(Lo),
          "max radial multiplicities",max(sum(v.values()) for v in Le.values()),
          max(sum(v.values()) for v in Lo.values()))

    # Independent literal-key control, preserving the two separate grade budgets.
    literal=even.keys() & odd.keys()
    actual=set()
    actual_directions=set()
    for k in literal:
        u,up=even[k]
        v,vp=odd[k]
        if norm(u)+norm(v)<=ycap and norm(up)+norm(vp)<=zcap:
            word=(u[0],v[0],u[1],v[1])
            assert transported_J((u,up),a,b,c)==tuple(mul((0,b*c),slot) for slot in (v,vp))
            actual.add(word)
            actual_directions.add(direction(k))

    # Charge the entire intersection, including directions whose child
    # grade pairs cannot jointly fit. The price never uses a matched word.
    joint=Le.keys() & Lo.keys()
    good_budget=set()
    raw_gauges=allowed_gauges=grade_comparisons=0
    for key in joint:
        left,right=Le[key],Lo[key]
        raw_gauges+=sum(left.values())*sum(right.values())
        for (u,up),nL in left.items():
            for (v,vp),nR in right.items():
                grade_comparisons+=1
                if u+v<=ycap and up+vp<=zcap:
                    allowed_gauges+=nL*nR
                    good_budget.add(key)
    split=gauss_gcd((p,0),(-pow(omega,2,p),1))
    assert norm(split)==p
    paid=Counter()
    positive=set()
    output=set()
    minima=Counter()
    for k in joint:
        least,hits,radial=price_line(k,a,b,c,p,omega,ycap,split)
        minima[least]+=1
        paid["native saturated line tests"]+=1
        paid["nonzero radial completions tested"]+=radial
        if hits:
            positive.add(k)
            for word in hits:
                assert evaluate(word,omega,p)==0 and 0<energy(word)<=ycap
            output.update(hits)
    assert output==actual and positive==actual_directions and positive<=good_budget
    print("common literal keys",len(literal),"within joined caps",len(actual),
          "their distinct directions",len(actual_directions))
    print("common projective keys",len(joint),"passing independent-share budgets",len(good_budget),
          "pair multiplicity before/after budgets",raw_gauges,allowed_gauges,
          "histogram-grade pair checks",grade_comparisons)
    false_after=good_budget-positive
    bad_lengths=sorted(v for v in minima if v>ycap)
    print("saturation charge",dict(paid),"over-cap common lines",len(joint)-len(positive),
          "over-cap after compatible child budgets",len(false_after),
          "smallest over-cap native line minimum",min(bad_lengths,default=None),
          "lowest native line minima and frequencies",sorted(minima.items())[:8])
    source=tuple(sorted(output))
    inverse={word:j for j,word in enumerate(source)}
    assert all(inverse[word]==j for j,word in enumerate(source))
    # The ambient audit follows frame acquisition, both joins and all line prices.
    ambient,nodes=ball([[int(i==j) for j in range(n)] for i in range(n)],
                        (0,)*n,Fraction(ycap))
    oracle={w for w in ambient if any(w) and evaluate(w,omega,p)==0}
    assert set(source)==oracle
    print("full original physical energy histogram",dict(sorted(Counter(map(energy,source)).items())),
          "independent physical audit nodes",nodes)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--prime",type=int,choices=(41,257),default=41)
    parser.add_argument("--cap-margin",type=int,choices=(0,1),default=0,
                        help="also test one grade above the input incumbent")
    args=parser.parse_args()
    run(args.prime,args.cap_margin)
