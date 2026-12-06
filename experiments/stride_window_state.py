"""Exact prefix-count preparation from simultaneous projected stride constraints.

The first two native reading rows give scalar progressions. Each remaining row
supplies an affordable planar ellipse whose parallel lines constrain that
progression's index modulo a stride. Generalized CRT compatibility and signed
inclusion-exclusion give an exact prefix counter without listing the combined
period. Acquisition and physical completion precede the independent full-ball
audit. Run python3 experiments/stride_window_state.py (requires SymPy).
"""

import argparse
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, sqrt

from learned_tower_prices import prepare_word_state
from native_binary_row_slicing import (
    gauss_basis, precompute_residuals, quadratic_range, restrict_affine, row_schedule,
)
from native_full_lane_join import energy, integer_ball, kernel_incumbent
from native_interval_inverse import dot
from native_interval_progressions import centered
from tower_seed import evaluate, interleave


def lines(p, cap, reading, t0, t1, base, step, last, work):
    """Slice the exact two-dimensional real projection by lattice lines."""
    row, multiplier, dual, norm = reading
    drift = dot(row, step)
    offset = centered(multiplier * t0, p) - dot(row, base)
    u, v, aa, ab, bb = gauss_basis(p, centered(multiplier*t1, p),
                                    energy(step), drift, norm)
    work["planar_reductions"] += 1
    du, dv = u[1] - drift*u[0], v[1] - drift*v[0]
    linear = dot(base, step)
    bu = linear*u[0] + offset*du/norm
    bv = linear*v[0] + offset*dv/norm
    constant = energy(base) + offset**2/norm
    line_range = quadratic_range(bb - ab**2/aa, bv - ab*bu/aa,
                                 constant - bu**2/aa - cap)
    runs = []
    if line_range is not None:
        for k in range(line_range[0], line_range[1]+1):
            work["parallel_lines_tested"] += 1
            inner = quadratic_range(aa, bu+ab*k, bb*k*k+2*bv*k+constant-cap)
            if inner is not None:
                clipped = restrict_affine(v[0]*k, u[0], last, *inner)
                if clipped is not None:
                    runs.append((k, *clipped))
    return u, v, du, dv, offset, dual, runs


def canonical_lists(lists):
    """Intersect duplicate moduli and fold divisors into larger moduli."""
    merged = {}
    for d, residues in lists:
        if d in merged:
            merged[d].intersection_update(residues)
        else:
            merged[d] = set(residues)
    for d in sorted(merged):
        multiples = [e for e in merged if e > d and e % d == 0]
        if multiples:
            e = min(multiples)
            merged[e] = {a for a in merged[e] if a % d in merged[d]}
            del merged[d]
    return [(d, r) for d, r in merged.items() if len(r) < d]


def signed_crt(lists, work):
    """Represent the exact intersection by signed single congruences."""
    terms = {(1, 0): 1}
    for d, residues in sorted(lists, key=lambda pair:min(len(pair[1]), 1+pair[0]-len(pair[1]))):
        negative = d - len(residues) + 1 < len(residues)
        exceptions = set(range(d)) - residues if negative else residues
        out = dict(terms) if negative else {}
        for (m, r), multiplicity in terms.items():
            common = gcd(m, d)
            reduced = d // common
            inverse = pow(m//common, -1, reduced)
            for b in exceptions:
                work["crt_pair_tests"] += 1
                if (b-r) % common:
                    continue
                shift = ((b-r)//common * inverse) % reduced
                key = (m*reduced, r+m*shift)
                coefficient = -multiplicity if negative else multiplicity
                out[key] = out.get(key, 0) + coefficient
        terms = {key: coefficient for key, coefficient in out.items() if coefficient}
        work["max_intermediate_terms"] = max(work["max_intermediate_terms"], len(terms))
    return terms


def prefix_count(terms, end):
    return sum(coefficient * (1+(end-r)//m)
               for (m, r), coefficient in terms.items())


def unrank(terms, last, index, work):
    left, right = 0, last
    while left < right:
        mid = (left + right) // 2
        work["unrank_prefix_counts"] += 1
        if prefix_count(terms, mid) > index:
            right = mid
        else:
            left = mid + 1
    return left


def restrict_label(terms, t0, t1, inverse, p, label, work):
    """Restrict each signed class to inverse*(t0+t1*z)=label mod p."""
    slope, rhs = inverse*t1, label-inverse*t0
    common = gcd(slope,p)
    if rhs % common:
        return {}
    period = p//common
    residue = (rhs//common * pow(slope//common,-1,period)) % period
    out = {}
    for (m,a), coefficient in terms.items():
        work["conditional_crt_tests"] += 1
        g = gcd(m,period)
        if (residue-a) % g:
            continue
        reduced = period//g
        k = ((residue-a)//g * pow(m//g,-1,reduced)) % reduced
        key = m*reduced,a+m*k
        out[key] = out.get(key,0)+coefficient
    return {key:v for key,v in out.items() if v}


def conditioned_windows(chosen, inverse, p, label, work):
    """Address the state reductions at a single output label."""
    result = []
    for size,t0,t1,last,terms,_ in chosen:
        clipped = restrict_label(terms,t0,t1,inverse,p,label,work)
        count = prefix_count(clipped,last)
        assert 0 <= count <= size
        result.append((clipped,count,Fraction(count,len(chosen)*size)))
    return result


def undo_weighted_state(amplitudes, weights):
    """Numerically apply inverse binary prefix rotations and check all other slots."""
    width = 1 << (len(amplitudes)-1).bit_length()
    amps = list(amplitudes)+[0.0]*(width-len(amplitudes))
    masses = list(weights)+[Fraction()]*(width-len(amplitudes))
    while width>1:
        next_amps,next_masses=[],[]
        for j in range(0,width,2):
            left,right = masses[j:j+2]
            total = left+right
            if total:
                c,s = sqrt(float(left/total)),sqrt(float(right/total))
                assert abs(-s*amps[j]+c*amps[j+1])<1e-12
                next_amps.append(c*amps[j]+s*amps[j+1])
            else:
                assert amps[j]==amps[j+1]==0
                next_amps.append(0.0)
            next_masses.append(total)
        amps,masses = next_amps,next_masses
        width //= 2
    return amps[0]


def audit_conditional_unpreparation(chosen, inverse, p, root, physical):
    """Classically visit the occupied labels to audit the two controlled inverses."""
    work=Counter()
    direct=[{} for _ in chosen]
    for b,(_,t0,t1,last,_,lists) in enumerate(chosen):
        for z in range(last+1):
            if all(z%d in residues for d,residues in lists):
                r=inverse*(t0+t1*z)%p
                direct[b].setdefault(r,[]).append(z)
    assert set(physical)==set().union(*(d.keys() for d in direct))
    max_overlaps=max_fiber=0
    weights={}
    for r,word in physical.items():
        amps,parts=[],[]
        data=conditioned_windows(chosen,inverse,p,r,work)
        pi=sum(x[2] for x in data)
        assert pi>0
        for b,(terms,count,part) in enumerate(data):
            offsets=direct[b].get(r,[])
            assert count==len(offsets)
            size,_,_,last,_,_=chosen[b]
            assert offsets==[unrank(terms,last,i,work) for i in range(count)]
            assert all(prefix_count(terms,z)-1==i for i,z in enumerate(offsets))
            amp=0.0 if not count else undo_weighted_state(
                [sqrt(1/(len(chosen)*size))]*count,[Fraction(1,count)]*count)
            amps.append(amp)
            parts.append(part)
            max_fiber=max(max_fiber,count)
        max_overlaps=max(max_overlaps,sum(bool(v) for v in parts))
        erased=undo_weighted_state(amps,parts)
        assert abs(erased-sqrt(float(pi)))<1e-12
        assert r==evaluate(word[::2],root**2,p)
        assert word not in weights
        weights[word]=pi
    assert sum(weights.values())==1
    return weights,work,max_overlaps,max_fiber


def acquire(n, p, root, cap, work, second_scale=1):
    weights, schedule = row_schedule(n, p, root)
    if second_scale < 1 or second_scale % p == 0:
        raise ValueError("second scale must be a positive unit modulo the prime")
    if second_scale != 1:
        row, multiplier = schedule[1]
        schedule[1] = (tuple(second_scale*x for x in row), second_scale*multiplier % p)
    return weights, pow(schedule[0][0][0], -1, p), acquire_rows(schedule,p,cap,work)


def bounded_stride_cells(columns,last,work):
    """Sweep all bounded Gauss progressions and express each cell in local coordinates."""
    events={0:[],last+1:[]}
    active=[Counter() for _ in columns]
    for i,(modulus,runs) in enumerate(columns):
        for first,final in runs:
            assert 0<=first<=final<=last
            residue=first%modulus
            events.setdefault(first,[]).append((i,residue,1))
            events.setdefault(final+1,[]).append((i,residue,-1))
    cuts=sorted(events)
    for low,stop in zip(cuts,cuts[1:]):
        for i,residue,change in events[low]:
            active[i][residue]+=change
            if active[i][residue]==0:
                del active[i][residue]
        work["endpoint_segments"]+=1
        if all(active):
            lists=[(d,{(r-low)%d for r in residues})
                   for (d,_),residues in zip(columns,active)]
            yield low,stop-1,lists


def acquire_rows(schedule, p, cap, work, bounded_sections=False):
    """Build stride windows from any independent modular reading schedule."""
    if len(schedule)<2 or schedule[0][1] != 1:
        raise ValueError("need at least two independent rows, with first multiplier one")
    first_rows = precompute_residuals(schedule[:2])
    _, _, first_dual, norm = first_rows[0]
    radius = isqrt(int(cap*norm))
    base = tuple(-radius*x for x in first_dual)
    # Each prospective next row is conditioned on the same first two.
    tests = [precompute_residuals(schedule[:2]+[r])[-1] for r in schedule[2:]]
    u,v,du,dv,offset,dual,runs = lines(p,cap,first_rows[1],-radius,1,
                                      base,first_dual,2*radius,work)
    windows = []
    for line, low, high in runs:
        start = v[0]*line + u[0]*low
        t0, t1, last = start-radius, u[0], high-low
        shift = offset + dv*line + du*low
        next_base = tuple(x+start*s+shift*y for x,s,y in zip(base,first_dual,dual))
        next_step = tuple(t1*s+du*y for s,y in zip(first_dual,dual))
        lists = []
        columns = []
        for reading in tests:
            direction,other,*_,sections = lines(p,cap,reading,t0,t1,next_base,next_step,last,work)
            # A vertical line fixes the old coordinate exactly in [0,last].
            modulus = abs(direction[0]) or last+1
            lists.append((modulus, {(other[0]*k) % modulus for k, _, _ in sections}))
            if bounded_sections:
                runs_here=[]
                for k,left,right in sections:
                    endpoints=(other[0]*k+direction[0]*left,other[0]*k+direction[0]*right)
                    runs_here.append((min(endpoints),max(endpoints)))
                columns.append((modulus,runs_here))
        work["candidate_offsets_before"] += last+1
        cells=bounded_stride_cells(columns,last,work) if bounded_sections else [(0,last,lists)]
        for low,high,local_lists in cells:
            reduced=canonical_lists(local_lists)
            terms=signed_crt(reduced,work)
            size=prefix_count(terms,high-low)
            assert 0<=size<=high-low+1
            windows.append((size,t0+t1*low,t1,high-low,terms,local_lists))
            work["progressions"]+=1
            work["candidate_offsets_after"]+=size
            work["signed_terms_total"]+=len(terms)
    return windows


def complete(n,p,root,cap,labels,work):
    left, right = {}, {}
    for word in integer_ball(n//2,cap):
        work["half_words_scanned"] += 1
        value = evaluate(word,root**2,p)
        for table,r in ((left,value), (right,-root*value % p)):
            if r and r in labels and (r not in table or (energy(word),word) < table[r]):
                table[r] = (energy(word),word)
    # Preserve the label on all failures, including zero, for reversible decoding.
    result = {}
    for r in labels:
        if r in left and r in right:
            result[r] = interleave(left[r][1],right[r][1])
            assert evaluate(result[r],root,p) == 0
        else:
            if r:
                result[r] = (centered(r,p),centered(-r*pow(root,-1,p),p))+(0,)*(n-2)
            else:
                result[r] = (p,)+(0,)*(n-1)
        assert any(result[r]) and evaluate(result[r],root,p)==0
        assert evaluate(result[r][::2],root**2,p)==r
    return result


def replay(n,p,root,all_windows=False,second_scale=1):
    if n<2 or n & (n-1) or not (p>2 and pow(root,n,p)==p-1):
        raise ValueError("expected a dyadic degree and an odd split prime with primitive root")
    weights = tuple(pow(root,i,p) for i in range(n))
    cap = energy(kernel_incumbent(p,weights))
    work = Counter()
    _, inverse, windows = acquire(n,p,root,cap,work,second_scale)
    viable = [v for v in windows if v[0]]
    if not viable:
        print(f"all {len(windows)} windows empty")
        return
    size = min(v[0] for v in viable)
    chosen = viable if all_windows else [v for v in viable if v[0] == size]
    lists = []
    for size,t0,t1,last,terms,_ in chosen:
        labels = [(t0+t1*unrank(terms,last,j,work))*inverse % p for j in range(size)]
        lists.append(labels)
    unique = set().union(*lists)
    physical = complete(n,p,root,cap,unique,work)
    source = [(0,labels,[physical[r] for r in labels]) for labels in lists]
    weights_state,gates = prepare_word_state(source)
    conditional,cond_work,overlaps,max_fiber=audit_conditional_unpreparation(
        chosen,inverse,p,root,physical)
    assert conditional==weights_state
    # Only after state preparation, directly check the lists and physical minimum.
    direct_checks = 0
    for count, _, _, last, terms, constraints in windows:
        expected = [z for z in range(last+1) if all(z % d in s for d,s in constraints)]
        direct_checks += last+1
        assert len(expected)==count
        assert all(prefix_count(terms,z)==i+1 for i,z in enumerate(expected))
    original = original_minima = 0
    minimum = cap+1
    for f in integer_ball(n,cap):
        original += 1
        if any(f) and evaluate(f,root,p)==0:
            q=energy(f)
            if q<minimum:
                minimum=q
                original_minima=0
            if q==minimum:
                original_minima+=1
    assert minimum<=cap
    mass = sum((prob for f,prob in weights_state.items() if energy(f)==minimum), Fraction())
    print(f"input {(n,p,root)}, input LLL cap {cap}, {len(viable)} nonempty windows")
    print(f"{len(chosen)} chosen windows of sizes {sorted({v[0] for v in chosen})}, "
          f"{len(unique)} named labels")
    print(f"preparation work {dict(work)}")
    print(f"exact minimum mass {mass}, {len(weights_state)} physical words, {len(gates)} rotations")
    print(f"conditional inverse audit: max windows per label {overlaps}, "
          f"max offsets per label/window {max_fiber}, {dict(cond_work)}")
    print(f"independent audits {direct_checks} progression offsets and {original} original words, "
          f"minimum {minimum} with {original_minima} witnesses")


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',nargs=3,type=int,default=(16,1153,194))
    parser.add_argument('--all-windows',action='store_true',
                        help="uniformly mix all nonempty windows; audit windows sharing a label")
    parser.add_argument('--second-scale',type=int,default=1,
                        help="scale the second reading as a positive p-unit for vertical controls")
    args=parser.parse_args()
    replay(*args.input,all_windows=args.all_windows,second_scale=args.second_scale)
