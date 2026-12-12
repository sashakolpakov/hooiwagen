"""Unmarked and denominator-marked states on all rounded native grade windows."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt

from ternary_projective_window import ADD, MUL, INV, POW, TRACE, WEIGHTS, Q, ROOTS, N, P, OMEGA
from orbit_invariant_window_readout import LocalRing


def tower_basis_check():
    # A_2 over its unramified quadratic subring has degree two at order 16.
    ring=LocalRing(16,2)
    unit=ring.add(ring.one,ring.roots[1])
    assert ring.unit(unit)
    pairs=set()
    for coeffs in product(range(9),repeat=4):
        v=ring.mul(unit,coeffs)
        w=ring.mul(ring.roots[1],v)
        pairs.add((ring.add(v,ring.sigma(v,9)),ring.add(w,ring.sigma(w,9))))
    assert len(pairs)==6561 and all(len({xy[j] for xy in pairs})==81 for j in (0,1))
    energy=[]
    for precision in (1,2):
        local=LocalRing(16,precision)
        blocks=[local.roots[j::2] for j in (0,1)]
        def fourth(points):
            differences=Counter(local.add(x,local.scale(y,-1)) for x,y in product(points,repeat=2))
            return sum(v*v for v in differences.values())
        measured=fourth(local.roots)
        # Independent centered real blocks, each of second moment eight.
        predicted=sum(map(fourth,blocks))+6*len(blocks[0])*len(blocks[1])
        assert measured==predicted
        energy.append(measured)
    print("order-16 relative trace coordinates:",len(pairs),"of 81x81 pairs,",
          "orbital fourth moments at precisions one and two:",energy)


def frequency(i):
    # Scalar frequency for the old even/odd evaluations before the chart (u,v)=(a,a+b).
    return POW[ROOTS[0]][i//2]


def exact_prices(cap, quadratic):
    # With no quadratic mark, each query uses only one scalar trit, grade and rounded check.
    # For the optional chirp, explicitly carry the nine possible lower denominator readings.
    all_bins = {}
    transitions = 0
    bin_visits = 0
    for s, direct_t in product(range(9), range(1 if quadratic else 9)):
        layer = {(0, 0, 0, 0): 1}
        for i in range(N):
            following = defaultdict(int)
            f = frequency(i)
            slope_coeff = s if i % 2 == 0 else 0
            if not quadratic:
                slope_coeff = ADD[slope_coeff][direct_t]
            trit = TRACE[MUL[slope_coeff][f]]
            for (e, residue, value, v), count in layer.items():
                limit = isqrt(cap-e)
                for digit in range(-limit, limit+1):
                    new_v = ADD[v][MUL[digit % 3][f]] if quadratic else 0
                    entry = (e+digit*digit, (residue+digit*WEIGHTS[i]) % Q,
                             (value+digit*trit) % 3, new_v)
                    following[entry] += count
                    transitions += 1
            layer = following
        for beta,t in product(range(9) if quadratic else (0,), range(9) if quadratic else (direct_t,)):
            bins = [[0, 0, 0] for _ in range(cap+1)]
            bin_visits += len(layer)
            for (e,residue,value,v),count in layer.items():
                if 2*min(residue,Q-residue)>e:
                    continue
                extra = TRACE[ADD[MUL[t][v]][MUL[beta][MUL[v][v]]]]
                bins[e][(value+extra)%3] += count
            for e,hist in enumerate(bins):
                # X+Y*zeta, zeta^2=-1-zeta.
                all_bins[beta,e,s,t] = (hist[0]-hist[2], hist[1]-hist[2],sum(hist))
    return all_bins,(transitions,bin_visits)


def squared(z):
    x,y=z
    return x*x-x*y+y*y


def turn(z, trit):
    x,y=z
    if trit==1:
        return -y,x-y
    if trit==2:
        return y-x,-x
    return x,y


def state_mass(table,beta,e):
    m = table[beta,e,0,0][2]
    scales = [1 << i for i in range((max(1,m)-1).bit_length()+1)]
    per_slope = Counter()
    for scale in scales:
        for u,v in product(range(9),repeat=2):
            if not v:
                continue
            real=imag=0
            for s,t in product(range(9),repeat=2):
                x,y,_=table[beta,e,s,t]
                if squared((x,y))<=scale*scale:
                    trit=-(TRACE[MUL[s][u]]+TRACE[MUL[t][v]]) % 3
                    a,b=turn((x,y),trit)
                    real+=a
                    imag+=b
            slope=MUL[u][INV[v]]
            per_slope[slope]+=Fraction(squared((real,imag)),(81*scale)**2*len(scales))
    assert sum(per_slope.values())<=1
    return per_slope


def original_children(cap):
    # Price each supplied output independently of the quantum state's weights.
    halves=[defaultdict(Counter) for _ in range(cap+1)]
    limit=isqrt(cap)
    for digits in product(range(-limit,limit+1),repeat=N//2):
        e=sum(x*x for x in digits)
        if e>cap:
            continue
        r=sum(x*pow(OMEGA,2*j,P) for j,x in enumerate(digits)) % P
        local=0
        for j,x in enumerate(digits):
            local=ADD[local][MUL[x%3][frequency(2*j)]]
        halves[e][r][local]+=1
    counts=defaultdict(Counter)
    totals=Counter()
    probes=0
    for e in range(1,cap+1):
        for slope in range(9):
            for el in range(e+1):
                for r,right in halves[e-el].items():
                    left=halves[el].get(-OMEGA*r%P)
                    probes+=1
                    if left is None:
                        continue
                    for a,m in left.items():
                        for b,w in right.items():
                            if slope==0:
                                totals[e]+=m*w
                            v=ADD[a][b]
                            if v and a==MUL[v][slope]:
                                counts[e][slope]+=m*w
    return counts,totals,probes


def support_from_unmarked(table,e):
    masses={}
    for u,v in product(range(9),repeat=2):
        a=b=0
        for s,t in product(range(9),repeat=2):
            trit=-(TRACE[MUL[s][u]]+TRACE[MUL[t][v]])%3
            x,y=turn(table[0,e,s,t][:2],trit)
            a+=x
            b+=y
        assert b==0 and a>=0 and a%81==0
        if a:
            masses[u,v]=a//81
    return masses


def main():
    tower_basis_check()
    cap=N
    unmarked,work0=exact_prices(cap,False)
    marked,work1=exact_prices(cap,True)
    assert all(marked[k]==v for k,v in unmarked.items())
    plain={}
    chirp={}
    for e in range(1,cap+1):
        plain[e]=state_mass(unmarked,0,e)
        chirp[e]=Counter()
        for beta in range(9):
            for lam,prob in state_mass(marked,beta,e).items():
                chirp[e][lam]+=prob/9

    # A source-only bound for every possibly covered complete scalar orbit.
    # At this first place, F9* is exactly the eight scalar rotations.
    certificates={}
    for e in range(1,cap+1):
        raw=support_from_unmarked(unmarked,e)
        v2=sum(v*v for v in raw.values())
        full=[]
        for lam in range(9):
            weights=[raw.get((MUL[lam][v],v),0) for v in range(1,9)]
            if min(weights)>0:
                full.append(sum(x*x for x in weights))
        certificates[e]=(len(full),Fraction(min(full),v2) if full else None)
    original,totals,probes=original_children(cap)
    minimum=min(e for e in totals if totals[e])
    assert sum(original[minimum].values())==totals[minimum]
    good=set(original[minimum])
    raw=support_from_unmarked(unmarked,minimum)
    active={MUL[u][INV[v]] for u,v in raw if v}
    v2=sum(v*v for v in raw.values())
    print("n,p,root",N,P,OMEGA,"grades",cap,"unmarked (DP transitions, final bin visits)",work0,
          "optional denominator (transitions, visits)",work1,"original child probes",probes)
    print("minimum",minimum,"original counts",dict(original[minimum]),
          "rounded records",sum(raw.values()),"distinct local records",len(raw),
          "distinct finite slopes",len(active),"V",v2)
    print("source-only (complete finite orbits, blind lower fraction)",certificates[minimum])
    for lam in sorted(good):
        mt=[m for (u,v),m in raw.items() if v and u==MUL[lam][v]]
        print("good slope",lam,"K",len(mt),"gamma",Fraction(sum(x*x for x in mt),v2))
    p0=sum(plain[minimum][lam] for lam in good)
    p1=sum(chirp[minimum][lam] for lam in good)
    assert p0>0 and p1>0
    print("good slope mass at first grade, uniform dyadic scale:",
          "unmarked",p0,float(p0),"denominator chirp",p1,float(p1))
    print("same first-grade contribution with uniform grade:",float(p0/cap),float(p1/cap))


if __name__=="__main__":
    main()
