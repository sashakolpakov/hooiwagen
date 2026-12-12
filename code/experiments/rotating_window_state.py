"""Exact initial Fourier-state mass on the eight rotated minima of a native grade.

Run python3 experiments/rotating_window_state.py. The row choice uses only
the populations of four rounded outer windows. Each direction rotates the
chosen chart before computing its tag. The signed last-frequency lines are
audited after this rule is fixed. The represented phase has q^5 entries;
the large-grid audit uses linear systems and projective directions, with
a literal q=7 control. The transported lists also drive a normalized sparse
amplitude preparation. All radical probability bounds use rational intervals.
The fixed input and grade are from earlier examples.
"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
import json
from math import isqrt


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def rotate(x,j):
    for _ in range(j):
        x = (-x[-1],)+x[:-1]
    return x


def choose_row(n,p,omega,grade,modulus):
    rad = isqrt(grade)
    # Every signed rotation orbit has this orientation: a maximum absolute
    # coefficient is in the first position, with a positive sign.
    oriented = [x for x in product(range(-rad,rad+1),repeat=n)
                if 0<x[0]==max(map(abs,x)) and dot(x,x)==grade]
    windows=[]
    for multiplier in range(1,n+1):
        weights=[]
        for i in range(n):
            raw=multiplier*pow(omega,i,p)%p
            weights.append((2*modulus*raw+p)//(2*p))
        def accept(x):
            r=dot(x,weights)%modulus
            return 2*min(r,modulus-r)<=grade
        windows.append([x for x in oriented if accept(x)])
    # The minimum and original prime are never inspected to choose this row.
    index=min(range(n),key=lambda j:(len(windows[j]),j))
    charges={'orientation cube points':(2*rad+1)**n,'oriented grade words':len(oriented),
             'rounded window tests':n*len(oriented),'window sizes':list(map(len,windows))}
    return index+1,windows[index],charges


def linear_count(rows,rhs,q,m,charges):
    # Number of solutions in m free coordinates, including zero equations.
    charges['linear systems']+=1
    matrix=[[x%q for x in row]+[b%q] for row,b in zip(rows,rhs,strict=True)]
    rank=0
    for col in range(m):
        pivot=next((i for i in range(rank,len(matrix)) if matrix[i][col]),None)
        if pivot is None:
            continue
        matrix[pivot],matrix[rank]=matrix[rank],matrix[pivot]
        row=matrix[rank]
        inv=pow(row[col],-1,q)
        for i,other in enumerate(matrix):
            if i==rank or not other[col]:
                continue
            factor=other[col]*inv%q
            matrix[i]=[(v-factor*w)%q for v,w in zip(other,row,strict=True)]
        rank+=1
        if rank==len(matrix):
            break
    if any(not any(row[:m]) and row[-1] for row in matrix):
        return 0
    return q**(m-rank)


def label_histograms(q,charts,orbit):
    charges=Counter()
    n=len(charts[0][0])
    m=n-1
    nr=q**n
    tag_count=0
    collision_dirs=0
    center_hits={x:[0]*q for x in orbit}
    one_tag_hits={x:[0]*q for x in orbit}
    exposed=Counter()
    for t in range(q):
        j=t%len(charts)
        y,z=charts[j]
        fixed=q**m
        for x in set(charts[j]).intersection(orbit):
            exposed[x]+=fixed
        delta=[a-b for a,b in zip(y,z,strict=True)]
        same=linear_count([delta[1:]],[-t*delta[0]],q,m,charges)
        collision_dirs+=same
        tag_count+=2*fixed-same
        for x,hist in center_hits.items():
            differences=[tuple(a-b for a,b in zip(word,x,strict=True)) for word in (y,z)]
            sides=[v[1:] for v in differences]
            for c in range(q):
                # u.(word-x)=c, with canonical u[0]=t.
                rhs=[c-t*v[0] for v in differences]
                singles=sum(linear_count([row],[value],q,m,charges) for row,value in zip(sides,rhs,strict=True))
                both=linear_count(sides,rhs,q,m,charges)
                hist[c]+=singles-both
                # Both matching equations hold precisely when the tag set
                # is a singleton and that tag matches the tested offset.
                one_tag_hits[x][c]+=both
    assert all(sum(hist)==tag_count for hist in center_hits.values())
    assert sum(exposed.values())==nr
    return center_hits, tag_count, collision_dirs, exposed, dict(charges), one_tag_hits


def physical_audit(n,p,omega,grade):
    rad=isqrt(grade)
    weights=[pow(omega,i,p) for i in range(n)]
    counts=Counter()
    words=[]
    for x in product(range(-rad,rad+1),repeat=n):
        e=dot(x,x)
        if 0<e<=grade and dot(x,weights)%p==0:
            counts[e]+=1
            if e==grade:
                words.append(x)
    assert min(counts)==grade
    assert set(words)=={rotate(words[0],j) for j in range(2*n)}
    return words,counts,(2*rad+1)**n


def literal_check(charts,orbit):
    q=7
    h,tag_count,same,_,_,_=label_histograms(q,charts,orbit)
    hist={x:[0]*q for x in orbit}
    tags=collisions=0
    for u in product(range(q),repeat=len(orbit[0])):
        listed={dot(u,x)%q for x in charts[u[0]%len(charts)]}
        tags+=len(listed)
        collisions+=len(listed)==1
        for x in orbit:
            off=dot(u,x)
            for s in listed:
                hist[x][(s-off)%q]+=1
    assert h==hist and tag_count==tags and same==collisions
    # Independently test the projective simplification for the union. Literal
    # offsets on every small-field direction must be constant away from zero
    # conditional on list size, also for the sparse-list normalization.
    universe={word for chart in charts for word in chart}
    by_size=Counter()
    hits={x:Counter() for x in orbit}
    for u in product(range(q),repeat=len(orbit[0])):
        listed={dot(u,y)%q for y in universe}
        k=len(listed)
        by_size[k]+=1
        for x in orbit:
            off=dot(u,x)
            for symbol in listed:
                hits[x][k,(symbol-off)%q]+=1
    for x in orbit:
        for k,count in by_size.items():
            assert hits[x][k,0]==count
            assert all(hits[x][k,c]*(q-1)==(k-1)*count for c in range(1,q))
    return q**len(orbit[0])


def radical_linear_interval(coeffs):
    # Square roots are enclosed with rational endpoints before any rounding.
    scale=10**70
    lo=hi=Fraction(0)
    for k,coeff in coeffs.items():
        floor=isqrt(k*scale*scale)
        a=Fraction(floor,scale)
        b=a if floor*floor==k*scale*scale else Fraction(floor+1,scale)
        lo+=coeff*(a if coeff>=0 else b)
        hi+=coeff*(b if coeff>=0 else a)
    return lo,hi


def squared_interval(bounds):
    a,b=bounds
    return (0 if a<=0<=b else min(a*a,b*b)),max(a*a,b*b)


def decimal_value(value):
    with localcontext() as ctx:
        ctx.prec=48
        return str(Decimal(value.numerator)/Decimal(value.denominator))


def certified_probability(lo,hi):
    assert 0<=lo<=hi<=1 and hi-lo < Fraction(1,10**60)
    # 48 significant digits are retained. At probabilities in [0,1] the
    # possible decimal display error is below 10^-47.
    return {'decimal':decimal_value((lo+hi)/2),'absolute error below':'1e-46'}


def baseline_sparse(q,nr,hist,one_hits,collisions):
    # Changing signs on a flat symbol register and loading a uniform list
    # are different state preparations. This audits the latter as a control.
    widths={1:collisions,2:nr-collisions}
    lo=hi=Fraction(0)
    for x,all_hits in hist.items():
        for j,h in enumerate(all_hits):
            one=one_hits[x][j]
            by_size={1:one,2:h-one}
            coeff={k:(Fraction(by_size[k],k)-Fraction(widths[k],q))/nr for k in widths}
            a,b=squared_interval(radical_linear_interval(coeff))
            lo+=a
            hi+=b
    return certified_probability(lo,hi)


def transported(q,chosen,charts,orbit):
    # Freezing the chosen physical chart and transforming the mask builds
    # the union over all signed rotations. Its full transport is independent
    # of the initial j(u), even though that index varies with u.
    n=len(chosen[0])
    universe={x for chart in charts for x in chart}
    nr=q**n
    assert len(universe)==2*n*len(chosen) and set(orbit)<=universe
    width=Counter({1:1})  # the zero mask
    prices=Counter()
    for pivot in range(n):
        for tail in product(range(q),repeat=n-1-pivot):
            u=(0,)*pivot+(1,)+tail
            symbols={dot(u,x)%q for x in universe}
            width[len(symbols)]+=q-1
            prices['nonzero projective directions audited']+=1
            prices['projective dot products audited']+=len(universe)
    assert sum(width.values())==nr
    N=len(orbit)
    W=len(universe)
    rho=Fraction(sum(k*c for k,c in width.items()),q*nr)
    # For any nonzero field scalar b, L(bu)=bL(u). Thus on a fixed
    # size stratum the hit counts at nonzero offsets are identical.
    # Every x in the actual orbit is represented at offset zero for all u.
    # Their nonzero-offset count per offset is (k-1)*width[k]/(q-1).
    assert all((k-1)*c%(q-1)==0 for k,c in width.items())
    signed_mass=Fraction(4*N,q-1)*(1-rho)**2
    signed_zero=sum(Fraction(c*(q-2*k)**2,nr*q*q) for k,c in width.items())
    coeff={k:Fraction(c,nr)*(Fraction(1,k)-Fraction(1,q)) for k,c in width.items()}
    lo,hi=squared_interval(radical_linear_interval(coeff))
    lo*=Fraction(N*q,q-1)
    hi*=Fraction(N*q,q-1)
    # eta=1 and every list has at most W elements. This rational lower bound
    # is N*q/(q-1)*(1/sqrt(W)-sqrt(W)/q)^2.
    analytic=Fraction(N*(q-W)**2,W*q*(q-1))
    assert lo>=analytic
    false_lo,false_hi=1-rho-hi,1-rho-lo
    # On the transported orbit every zero offset belongs to its list.
    # Its centered unit-vector amplitude is sqrt(k*q*(q-k))/(k*q).
    centered_coefficients = Counter()
    for list_size, direction_count in width.items():
        radicand = list_size * q * (q - list_size)
        centered_coefficients[radicand] += Fraction(direction_count, nr * list_size * q)
    centered_lo, centered_hi = squared_interval(radical_linear_interval(centered_coefficients))
    centered_lo *= Fraction(N * q, q - 1)
    centered_hi *= Fraction(N * q, q - 1)
    centered_bound = Fraction(N * (q - W), W * (q - 1))
    assert centered_lo >= centered_bound
    return {'transported full tag-list transfers per mask':2*n,
            'symbol-only predicate calls if querying all tags':2*n*q,
            'direct dot products per mask with materialized chart':len(universe),
            'number of represented directions':nr,'input-compiled signed rotations':W,
            'width histogram':dict(sorted(width.items())),'mask audit costs':dict(prices),
            'list density':str(rho),'eta':1,
            'sign state orbit mass':str(signed_mass),'sign state decimal':float(signed_mass),
            'sign state zero last frequency':str(signed_zero),'sign state false line mass':str(1-signed_zero-signed_mass),
            'normalized list orbit mass':certified_probability(lo,hi),
            'normalized list bound from W':str(analytic),
            'normalized list zero last frequency':str(rho),
            'normalized list false line mass':certified_probability(false_lo,false_hi),
            'centered list orbit mass':certified_probability(centered_lo, centered_hi),
            'centered list bound from W':str(centered_bound),
            'centered list zero last frequency':'0',
            'normalized exact orbit mass formula':'N*q/(q-1) * [sum_k Pr(width=k)*(1/sqrt(k)-sqrt(k)/q)]^2',
            'signed exact orbit mass formula':'4*N/(q-1) * (1-rho)^2'}


def replay():
    n,p,omega,grade,modulus,q=4,41,3,7,15,37
    assert pow(omega,n,p)==p-1
    row,chosen,prices=choose_row(n,p,omega,grade,modulus)
    assert len(chosen)==2
    charts=[tuple(rotate(x,j) for x in chosen) for j in range(2*n)]
    # Rule is now fixed. The following checks use the original minimum for audit.
    orbit,counts,cube=physical_audit(n,p,omega,grade)
    assert all(len(set(chart).intersection(orbit))==1 for chart in charts)
    hist,tags,collisions,exposure,charged,one_hits=label_histograms(q,charts,orbit)
    nr=q**n
    rho=Fraction(tags,q*nr)
    eta=sum(Fraction(v,nr) for v in exposure.values())
    per_x={}
    masses=[]
    aligned=Fraction()
    for x,h in hist.items():
        # Normalized DFT of the sign 2*listed-1, summed over nonzero final
        # frequencies. Distinct physical x give disjoint frequency lines.
        fs=[Fraction(t,nr) for t in h]
        mass=Fraction(4,q)*sum((v-rho)**2 for v in fs)
        bound=Fraction(4,q-1)*(fs[0]-rho)**2
        assert mass>=bound
        aligned+=fs[0]
        masses.append(mass)
        per_x[str(x)]={'chart exposure':str(Fraction(exposure[x],nr)),
                       'f_x(0)':str(fs[0]),'unconditional Fourier mass':str(mass)}
    nkeys=len(orbit)
    max_width=max(map(len,charts))
    assert aligned>=eta==1 and q>=2*nkeys*max_width
    bound=Fraction(4,nkeys*(q-1))*max(0,eta-nkeys*rho)**2
    simple_bound=eta**2/Fraction(nkeys*(q-1))
    assert sum(masses)>=bound>=simple_bound
    # A direction has either one or two tags. Its k=0 probability is the
    # squared mean sign in the last register. Sum over all first frequencies.
    zero_k=Fraction(collisions*(q-2)**2+(nr-collisions)*(q-4)**2,nr*q*q)
    false=1-zero_k-sum(masses)
    assert false>=0
    return {'input':[n,p,omega],'grade':grade,'rounded modulus':modulus,
            'field':q,'preparation':{'row':row,'selected relaxed words':chosen,
                                    'chart index':'canonical u0 modulo 8',**prices},
            'physical audit':{'prior shells empty':list(range(1,min(counts))),
                              'grade counts':dict(counts),'cube words tested':cube,
                              'distinct physical words':nkeys},
            'direction count':nr,'phase domain':nr*q,'tag collisions':collisions,
            'mean list density rho':str(rho),'rotation coverage eta':str(eta),
            'sum f_x(0)':str(aligned),'N':nkeys,'s':max_width,'2Ns':2*nkeys*max_width,
            'rho-based orbit bound':str(bound),'bound under q >= 2Ns':str(simple_bound),
            'unconditional orbit mass':str(sum(masses)),'orbit mass decimal':float(sum(masses)),
            'false decoded line mass':str(false),'zero last-frequency mass':str(zero_k),
            'per physical word':per_x,'linear audit charges':charged,
            'q7 literal control directions':literal_check(charts,orbit),
            'single rotation normalized list orbit mass':baseline_sparse(q,nr,hist,one_hits,collisions),
            'transported union':transported(q,chosen,charts,orbit),
            'direct uniform two-record ground mass':str(Fraction(len(set(chosen)&set(orbit)),len(chosen)))}


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
