"""Frozen exhaustive comparison for two dyadic tracks and their weighted image."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PRIMES = (17, 41, 73, 97, 113, 193, 257)
N = 4
CAP = 3


def center(t, m):
    v = t % m
    return v - m if 2 * v >= m else v


def fiber(t, h):
    m = 1 + h*h
    r = center(h*t, m)
    numerator = t*t + r*r
    assert numerator % m == 0
    rs = (r, -r) if 2*abs(r) == m else (r,)
    lifts = []
    for r0 in rs:
        assert (t+h*r0) % m == (h*t-r0) % m == 0
        x, y = (t+h*r0)//m, (h*t-r0)//m
        assert x+h*y == t and x*x+y*y == numerator//m
        lifts.append((x, y))
    return numerator//m, sorted(lifts)


def vectors(d, bound):
    if d == 0:
        yield ()
        return
    for a in range(-isqrt(bound), isqrt(bound)+1):
        for tail in vectors(d-1, bound-a*a):
            yield (a,)+tail


def energy(v):
    return sum(x*x for x in v)


def check(v, omega, p):
    return sum(a*(omega**i) for i, a in enumerate(v)) % p


def pair_shell(p, omega, h):
    eligible=[v for v in vectors(2*N,CAP) if any(v) and
              (check(v[:N],omega,p)+h*check(v[N:],omega,p)) % p == 0]
    minimum=min(map(energy,eligible))
    return minimum, {v for v in eligible if energy(v)==minimum}, len(eligible)


def image_shell(p, omega, h):
    m=1+h*h
    terms={t:fiber(t,h) for t in range(-isqrt(CAP*m),isqrt(CAP*m)+1)}
    terms={t:q for t,q in terms.items() if q[0]<=CAP}
    best=CAP+1; shell=set(); lifts=set(); admissible=0
    for z in product(terms,repeat=N):
        weight=sum(terms[t][0] for t in z)
        if not any(z) or weight>CAP or check(z,omega,p): continue
        admissible+=1
        if weight>best: continue
        if weight<best: best=weight; shell.clear(); lifts.clear()
        shell.add(z)
        for lift in product(*(terms[t][1] for t in z)):
            lifts.add(tuple(t[0] for t in lift)+tuple(t[1] for t in lift))
    return (best if shell else None),shell,lifts,admissible


def ordinary_prefix(p,omega,bound):
    # Enumerates the ordinary 4-D coefficient ball by two independent pair tables.
    left=defaultdict(list); right=defaultdict(list)
    for v in vectors(2,bound):
        e=energy(v); s=check(v,omega,p)
        left[s].append(e);right[(-omega*omega*s)%p].append(e)
    occupied=0; less=0; equal=0
    for s,values in left.items():
        rr=sorted(right[s]); rhs_bits=0
        for e in set(rr): rhs_bits|=1<<e
        for e,multiplicity in Counter(values).items():
            target=bound-e
            lt,le=bisect_left(rr,target),bisect_right(rr,target)
            less+=multiplicity*lt; equal+=multiplicity*(le-lt)
            occupied |= rhs_bits << e
    occupied &= (1<<(bound+1))-2
    assert (occupied>>bound)&1 and equal>0 and less>=1
    smallest=(occupied&-occupied).bit_length()-1
    return {'ordinary_minimum_squared':smallest,'strictly_earlier_nonzero_words':less-1,
            'strictly_earlier_occupied_shells':occupied.bit_count()-1,
            'all_native_words_at_first_winning_radius':equal}


def case(p,omega):
    h0=center(-1-omega,p)
    h=h0
    while 1+h*h<=CAP: h+=p
    mu,original,eligible_pairs=pair_shell(p,omega,h)
    wm,image,lifts,eligible_images=image_shell(p,omega,h)
    assert wm==mu and lifts==original
    assert {tuple(v[i]+h*v[N+i] for i in range(N)) for v in original}==image
    bound=min(map(energy,image))
    wins_at_bound=sum(energy(v)==bound for v in image)
    a=ordinary_prefix(p,omega,bound)
    assert a['all_native_words_at_first_winning_radius']>=wins_at_bound>0
    raw_m=1+h0*h0
    record={'p':p,'omega':omega,'centered_h':h0,'h':h,'M':1+h*h,
            'pair_minimum':mu,'weighted_minimum':wm,'pair_shell':len(original),
            'weighted_shell':len(image),'pair_words_through_cap':eligible_pairs,
            'weighted_words_through_cap':eligible_images,'first_winning_ordinary_energy':bound,
            'winning_native_words_at_first_radius':wins_at_bound,
            'unsuccessful_native_words_tied_at_first_radius':a['all_native_words_at_first_winning_radius']-wins_at_bound,
            **a,'original_minimizers':sorted(original),'weighted_minimizers':sorted(image)}
    if raw_m<=CAP:
        raw_mu,raw_im,raw_lifts,_=image_shell(p,omega,h0)
        record['unadjusted_centered_lift']={'M':raw_m,'nonzero_image_minimum_through_cap':raw_mu,
             'native_shell_size':len(raw_im),'off_origin_fiber_extremizers':len(raw_lifts),
             'predicted_pair_minimum':min(raw_m,raw_mu if raw_mu is not None else CAP+1)}
        assert record['unadjusted_centered_lift']['predicted_pair_minimum']==mu
    return record


def digest(path):return sha256(path.read_bytes()).hexdigest()


def run():
    manifest=json.loads((HERE/'manifest.json').read_bytes())
    assert manifest['source_hashes']=={name:digest(HERE/name) for name in ('replay.py','protocol.json')}
    for h in range(-9,10):
        for t in range(-35,36):
            value,lifts=fiber(t,h)
            # y=0 already has cost t^2, so any minimizer satisfies |y|<=|t|.
            costs=[((t-h*y)**2+y*y,(t-h*y,y)) for y in range(-abs(t),abs(t)+1)]
            assert value==min(q for q,_ in costs)
            assert lifts==sorted(a for q,a in costs if q==value)
    outcomes=[]
    for p in PRIMES:
        roots=[w for w in range(1,p) if pow(w,4,p)==p-1]
        assert len(roots)==4
        for w in roots:outcomes.append(case(p,w))
    output={'manifest_sha256':digest(HERE/'manifest.json'),'scalar_fibers_checked':19*71,
            'ties_examples':[{'h':h,'t':t,'minimum':fiber(t,h)[0],
                               'lifts':fiber(t,h)[1]} for h,t in ((1,1),(3,5))],
            'cases':outcomes}
    (HERE/'result.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    run()
