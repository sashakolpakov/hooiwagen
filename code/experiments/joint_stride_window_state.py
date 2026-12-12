"""Prepare shared labels from independently projected even and odd stride windows.

Count exact pairs with equal prime labels by two Euclidean floor sums per
pair of signed congruence terms. The chosen CRT windows and total normalization
are computed before querying any original opposite fiber. The finite replay
audits branch probabilities and integer rank/unrank, without simulating a
quantum device. All marked native fixtures and synthetic arithmetic checks are
reported separately.

Use --direct-support --bounded-sections --source-only to build the actual
rotation-filtered physical state and price the pure lane without the audits.
"""

import argparse
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import sqrt
from random import Random

from cold_window_state import Work, floor_sum
from learned_tower_prices import is_odd_prime
from native_binary_row_slicing import precompute_residuals, quadratic_range
from native_full_lane_join import energy, integer_ball, kernel_incumbent, orbit_carrier
from native_interval_inverse import dot
from native_interval_progressions import centered
from stride_window_state import (
    acquire_rows, complete, prefix_count, restrict_label, signed_crt,
    undo_weighted_state, unrank,
)
from tower_seed import evaluate, interleave


@dataclass
class Window:
    origin: int
    slope: int
    last: int
    terms: dict

    def label(self, z, p):
        return (self.origin+self.slope*z) % p

    def at(self, r, p, work):
        return restrict_label(self.terms,self.origin,self.slope,1,p,r,work)


def progression_pairs(ni,nj,a,b,c,p,work):
    """Count 0<=i<ni, 0<=j<nj with a*i = c+b*j (mod p)."""
    if not ni or not nj:
        return 0
    a,b,c=a%p,b%p,c%p
    if b:
        inv=pow(b,-1,p)
        step=a*inv%p
        origin=-c*inv%p
        return (floor_sum(ni,p,-step,nj-1-origin,work) -
                floor_sum(ni,p,-step,-1-origin,work))
    if a:
        return nj * ((ni+p-1-(c*pow(a,-1,p)%p))//p)
    return ni*nj if not c else 0


def pair_count(left,right,p,xend,yend,work,counts):
    """Exact count on the prefix rectangle, using constant work per floor sum."""
    if xend<0 or yend<0:
        return 0
    total=0
    for (m,a),cw in left.terms.items():
        ni=1+(xend-a)//m
        if not ni:
            continue
        for (n,b),dw in right.terms.items():
            nj=1+(yend-b)//n
            if not nj:
                continue
            counts["term_pairs"]+=1
            const=right.origin+right.slope*b-left.origin-left.slope*a
            total+=cw*dw*progression_pairs(ni,nj,left.slope*m,right.slope*n,const,p,work)
    assert total>=0
    return total


def unrank_pair(left,right,p,index,fs,work):
    lo,hi=0,left.last
    while lo<hi:
        mid=(lo+hi)//2
        if pair_count(left,right,p,mid,right.last,fs,work)>index:
            hi=mid
        else:
            lo=mid+1
    x=lo
    before=pair_count(left,right,p,x-1,right.last,fs,work)
    label=left.label(x,p)
    clipped=right.at(label,p,work)
    assert 0<=index-before<prefix_count(clipped,right.last)
    y=unrank(clipped,right.last,index-before,work)
    assert label==right.label(y,p)
    assert index==before+prefix_count(clipped,y)-1
    return x,y


def child_windows(raw, factor, p, work):
    result=[]
    for _, t0,t1,last,terms,_ in raw:
        zero=restrict_label(terms,t0,t1,factor,p,0,work)
        active=dict(terms)
        for key,value in zero.items():
            active[key]=active.get(key,0)-value
        active={key:v for key,v in active.items() if v}
        if prefix_count(active,last):
            result.append(Window(t0*factor%p,t1*factor%p,last,active))
    return result


def direct_offsets(window,p):
    by_label={}
    for z in range(window.last+1):
        if sum(c for (m,a),c in window.terms.items() if z%m==a):
            by_label.setdefault(window.label(z,p),[]).append(z)
    return by_label


def rotation_intersections(support_by_split,n,p,root,cap,work):
    """Intersect the input-chosen powers in order, then enforce alternating splits."""
    all_labels=set().union(*support_by_split.values())
    same=set(all_labels)
    coherent={e:set(rs) for e,rs in support_by_split.items()}
    counts=[]
    coherent_counts=[]
    factor=1
    for shift in range(2*n):
        work["all_split_rotation_tests"]+=len(same)
        same={r for r in same if factor*r%p in all_labels}
        for e,rs in coherent.items():
            work["fixed_split_rotation_tests"]+=len(rs)
            target=cap-e if shift%2 else e
            coherent[e]={r for r in rs if factor*r%p in support_by_split[target]}
        union=set().union(*coherent.values())
        assert union<=same
        counts.append(len(same))
        coherent_counts.append(len(union))
        factor=(-root*factor)%p
    assert factor==1 and {(-root*r)%p for r in same}==same
    assert {(-root*r)%p for r in union}==union
    return counts,coherent_counts,same,union


def materialize_rotation_state(pairs,n,p,root,cap,total):
    """Unrank only matched tuples before reading any physical word."""
    split_labels={e:set() for e in range(1,cap)}
    work=Counter()
    fs=Work()
    for e,left,right,size in pairs:
        for index in range(size):
            x,y=unrank_pair(left,right,p,index,fs,work)
            label=left.label(x,p)
            assert label==right.label(y,p)
            split_labels[e].add(label)
            work["matched_tuples_unranked"]+=1
    assert work["matched_tuples_unranked"]==total
    counts,coherent_counts,whole,coherent=rotation_intersections(split_labels,n,p,root,cap,work)
    print(f"rotation support acquisition {dict(work)}, {fs.floor_sums} floor sums, "
          f"{fs.euclidean_steps} Euclidean steps")
    print(f"rotation intersection sizes, 1 through {2*n} shifts: {counts}")
    print(f"alternating-budget rotation intersection sizes: {coherent_counts}")
    return split_labels,sorted(whole),sorted(coherent)


def native_uniform_outputs(table,words,root,p):
    """Prepare uniform ranks, clear the rank by table inversion and the key by evaluation."""
    inverse={r:i for i,r in enumerate(table)}
    assert len(inverse)==len(table)
    if not table:
        return {}
    masses={}
    for i,key in enumerate(table):
        assert inverse[key]==i
        word=words[key]
        assert evaluate(word[::2],root**2,p)==key
        assert any(word) and evaluate(word,root,p)==0 and word not in masses
        masses[word]=Fraction(1,len(table))
    assert sum(masses.values())==1
    amp=undo_weighted_state([sqrt(float(w)) for w in masses.values()],[1]*len(masses))
    assert abs(amp-1)<1e-12
    return masses


def affine_child(rows,r,p,half_root,cap,work):
    """Return the cheapest nonzero integral lift through cap, with every wrap priced."""
    best=None
    m=len(rows)
    work["affine_child_calls"]+=1
    def visit(index,base,cost):
        nonlocal best
        work["affine_child_nodes"]+=1
        if index==m:
            if any(x.denominator!=1 for x in base):
                return
            word=tuple(int(x) for x in base)
            if not any(word) or evaluate(word,half_root,p)!=r:
                return
            assert energy(word)==cost<=cap
            work["affine_child_integral_leaves"]+=1
            candidate=(int(cost),word)
            if best is None or candidate<best:
                best=candidate
            return
        row,_,dual,norm=rows[index]
        offset=centered(row[0]*r,p)-dot(row,base)
        limit=cap if best is None else best[0]
        limits=quadratic_range(p*p/norm,p*offset/norm,cost+offset**2/norm-limit)
        if limits is None:
            return
        for k in range(limits[0],limits[1]+1):
            diff=offset+p*k
            visit(index+1,tuple(a+diff*b for a,b in zip(base,dual)),cost+diff**2/norm)
    visit(0,(Fraction(0),)*m,Fraction(0))
    return best


def complete_label_orbits(table,schedule,n,p,root,cap,work):
    """Complete one representative per rotation orbit and separately price pure words."""
    rows=precompute_residuals(schedule)
    best_pure=affine_child(rows,0,p,root**2,cap,work)
    words={}
    inv=pow(root,-1,p)
    for seed in table:
        if seed in words:
            continue
        left=affine_child(rows,seed,p,root**2,cap,work)
        right=affine_child(rows,-seed*inv%p,p,root**2,cap,work)
        if left is not None and right is not None:
            word=interleave(left[1],right[1])
        else:
            word=(centered(seed,p),centered(-seed*inv,p))+(0,)*(n-2)
        r=seed
        for _ in range(2*n):
            assert r not in words and evaluate(word[::2],root**2,p)==r
            words[r]=word
            word=(-word[-1],)+word[:-1]
            r=-root*r%p
        work["physical_orbits_completed"]+=1
    assert set(words)==set(table)
    return words,best_pure


def direct_support_state(left,schedule,work,n,p,root,cap,source_only=False):
    """Use short local lists directly, preserving their native affine labels."""
    lane={}
    for e,windows in left.items():
        lane[e]=set()
        for window in windows:
            size=prefix_count(window.terms,window.last)
            for i in range(size):
                z=unrank(window.terms,window.last,i,work)
                r=window.label(z,p)
                assert r!=0
                lane[e].add(r)
                work["child_offsets_unranked"]+=1
    # The independent half problems here have identical physical coefficients.
    # The odd half contributes minus omega times the local evaluation.
    split={}
    for e in lane:
        right={(-root*r)%p for r in lane[cap-e]}
        work["right_labels_relabelled"]+=len(right)
        work["budget_join_memberships"]+=min(len(lane[e]),len(right))
        split[e]=lane[e] & right
    counts,fixed_counts,whole,fixed=rotation_intersections(split,n,p,root,cap,work)
    table=sorted(whole)
    words,pure=complete_label_orbits(table,schedule,n,p,root,cap,work)
    print(f"direct native input {(n,p,root)}, LLL cap {cap}; "
          f"ordinary label counts {counts}; fixed-split counts {fixed_counts}")
    print(f"direct state work {dict(work)}; reconstructed {len(table)} physical keys")
    spectra=[]
    for final in [table,sorted(fixed)]:
        distribution=native_uniform_outputs(final,words,root,p)
        spectrum=Counter()
        for word,prob in distribution.items():
            spectrum[energy(word)]+=prob
        spectra.append(spectrum)
    print("pre-audit uniform physical spectra (all splits, alternating budget): "
          + " ".join(str(sorted(spectrum.items())) for spectrum in spectra))
    candidates=[energy(w) for w in words.values()]
    if pure is not None:
        candidates.append(pure[0])
    assert candidates
    certificate=min(candidates)
    assert certificate<=cap
    print(f"pre-audit mixed/pure certificate: least physical energy {certificate}, "
          f"pure child through {cap}: {pure and pure[0]}")
    if source_only:
        return
    best=cap+1
    ground_labels=set()
    probes=0
    for word in integer_ball(n,cap):
        probes+=1
        if not any(word) or evaluate(word,root,p):
            continue
        q=energy(word)
        if q<best:
            best=q
            ground_labels.clear()
        if q==best:
            label=evaluate(word[::2],root**2,p)
            if label:
                ground_labels.add(label)
    assert ground_labels<=fixed
    assert best==certificate
    for support,spectrum in [(whole,spectra[0]),(fixed,spectra[1])]:
        if support:
            assert spectrum[best]==Fraction(len(ground_labels),len(support))
    print(f"independent original audit at {probes} words: minimum {best}, "
          f"{len(ground_labels)} distinct nonzero minimum labels")


def arithmetic_checks():
    rng=Random(77149)
    work=Counter()
    fs=Work()
    for _ in range(500):
        p=rng.choice([3,5,7,11])
        windows=[]
        for __ in range(2):
            specs=[]
            for d in rng.sample(range(2,12),rng.randrange(1,4)):
                specs.append((d,set(rng.sample(range(d),rng.randrange(d+1)))))
            windows.append(Window(rng.randrange(p),rng.randrange(p),rng.randrange(35),
                                  signed_crt(specs,work)))
        left,right=windows
        direct_left,direct_right=[direct_offsets(w,p) for w in windows]
        pairs=sorted((x,y) for r,xs in direct_left.items() for x in xs for y in direct_right.get(r,[]))
        assert len(pairs)==pair_count(left,right,p,left.last,right.last,fs,work)
        for x,y in [(rng.randint(-1,left.last),rng.randint(-1,right.last)) for _ in range(3)]:
            assert pair_count(left,right,p,x,y,fs,work)==sum(i<=x and j<=y for i,j in pairs)
        if pairs:
            index=rng.randrange(len(pairs))
            assert pairs[index]==unrank_pair(left,right,p,index,fs,work)

    # Both lengths have complete L*p periods, so each residue has known equal count.
    p=65537
    x=Window(7,3,p*35*(1<<150)-1,signed_crt([(5,{0,2,3,4}),(7,{1,4})],work))
    y=Window(9,2,p*11*(1<<190)-1,signed_crt([(11,{1,7,8})],work))
    big=pair_count(x,y,p,x.last,y.last,fs,work)
    assert big==p*8*3*(1<<340)
    for index in [0,big//2,big-1]:
        unrank_pair(x,y,p,index,fs,work)
    print(f"synthetic: 500 direct finite joins; two wide windows have a "
          f"{big.bit_length()}-bit count, three exact rank/unrank checks")


def native_run(n,p,root,bounded_sections=False,direct_support=False,source_only=False):
    weights=[pow(root,i,p) for i in range(n)]
    cap=energy(kernel_incumbent(p,weights))
    work=Counter()
    fs=Work()
    rows=orbit_carrier(p,weights[::2])
    inv=pow(rows[0][0],-1,p)
    schedule=[(r,r[0]*inv%p) for r in rows]
    raw={e:acquire_rows(schedule,p,e,work,bounded_sections) for e in range(1,cap)}
    # Each side is constructed from its own capped child. The right multiplies
    # the local residue by -omega. All proper positive budget splits are paid.
    left={e:child_windows(w,inv,p,work) for e,w in raw.items()}
    if direct_support:
        direct_support_state(left,schedule,work,n,p,root,cap,source_only)
        return
    right={e:child_windows(w,-root*inv,p,work) for e,w in raw.items()}
    pairs=[]
    cumulative=[0]
    for e in range(1,cap):
        for x in left[e]:
            for y in right[cap-e]:
                work["window_pairs"]+=1
                number=pair_count(x,y,p,x.last,y.last,fs,work)
                if number:
                    pairs.append((e,x,y,number))
                    cumulative.append(cumulative[-1]+number)
    total=cumulative[-1]
    if not total:
        raise ValueError("the mixed reference state is empty at the input cap")

    print(f"native input {(n,p,root)}, native LLL cap {cap}, {len(pairs)} nonempty window pairs, "
          f"{total} labeled matches")
    print(f"source counting {dict(work)}, {fs.floor_sums} floor sums, {fs.euclidean_steps} Euclidean steps")
    split_labels,whole_table,coherent_table=materialize_rotation_state(pairs,n,p,root,cap,total)
    whole_orbits=set(whole_table)
    coherent_orbits=set(coherent_table)
    # Price the two materialized uniform states plus draws from the weighted source.
    rng=Random(296245)
    draw_cost=Counter()
    sample_labels=[]
    for _ in range(12):
        rank=rng.randrange(total)
        which=bisect_right(cumulative,rank)-1
        _,x,y,_=pairs[which]
        i,j=unrank_pair(x,y,p,rank-cumulative[which],fs,draw_cost)
        sample_labels.append(x.label(i,p))
    words=complete(n,p,root,cap,set(sample_labels)|whole_orbits,draw_cost)
    assert all(evaluate(w,root,p)==0 for w in words.values())
    uniform_outputs=native_uniform_outputs(whole_table,words,root,p)
    fixed_outputs=native_uniform_outputs(coherent_table,words,root,p)
    spectra=[]
    for masses in [uniform_outputs,fixed_outputs]:
        spectrum=Counter()
        for word,mass in masses.items():
            spectrum[energy(word)]+=mass
        spectra.append(spectrum)
    print(f"pre-audit physical readout: {len(set(sample_labels))} distinct labels from twelve "
          f"draws, {len(whole_orbits)} filtered labels, {len(words)} queries in one half-ball pass, "
          f"work {dict(draw_cost)}")
    print("pre-audit uniform physical spectra (all splits, alternating budget): "
          + " ".join(str(sorted(spectrum.items())) for spectrum in spectra))

    # Exhaustive comparison below is separate from counting and rank/unrank.
    checks=Counter()
    direct_weights=Counter()
    grouped_amplitudes={}
    by_window={id(w):direct_offsets(w,p) for e in left for w in left[e]+right[e]}
    left_counts={}; right_counts={}
    for e in range(1,cap):
        for tables,output in [(left,left_counts),(right,right_counts)]:
            summed=Counter()
            for window in tables[e]:
                for r,zs in by_window[id(window)].items():
                    summed[r]+=len(zs)
            output[e]=summed
    for _,x,y,number in pairs:
        a,b=by_window[id(x)],by_window[id(y)]
        ref=sum(len(a[r])*len(b[r]) for r in a.keys() & b.keys())
        assert ref==number
        for r in a.keys() & b.keys():
            nleft,nright=len(a[r]),len(b[r])
            direct_weights[r]+=nleft*nright
            # Undo the two uniforms conditional on this named pair of windows and r.
            cleared_x=undo_weighted_state([1/sqrt(total)]*nleft,[1]*nleft)
            cleared_y=undo_weighted_state([cleared_x]*nright,[1]*nright)
            grouped_amplitudes.setdefault(r,[]).append((cleared_y,nleft*nright))
    assert sum(direct_weights.values())==total
    assert all(split_labels[e]==set(left_counts[e]) & set(right_counts[cap-e])
               for e in range(1,cap))
    # Conditional erase of the window pair and both offsets uses the product
    # of local conditional counts. Check the factored expression at every key.
    weighted={}
    for r in direct_weights:
        mass=0
        for e in range(1,cap):
            for windows,reference in [(left[e],left_counts[e]),(right[cap-e],right_counts[cap-e])]:
                actual=sum(prefix_count(w.at(r,p,checks),w.last) for w in windows)
                assert actual==reference[r]
            mass+=left_counts[e][r]*right_counts[cap-e][r]
        assert mass==direct_weights[r]
        weighted[r]=Fraction(mass,total)
        amps,masses=zip(*grouped_amplitudes[r])
        cleared=undo_weighted_state(amps,masses)
        assert abs(cleared-sqrt(float(weighted[r])))<1e-12
    label_words=complete(n,p,root,cap,weighted,checks)
    minimum=cap+1
    num_minima=parent_words=0
    mixed_ground_labels=set()
    for word in integer_ball(n,cap):
        parent_words+=1
        if any(word) and evaluate(word,root,p)==0:
            q=energy(word)
            if q<minimum:
                minimum,num_minima=q,0
                mixed_ground_labels.clear()
            if q==minimum:
                num_minima+=1
                label=evaluate(word[::2],root**2,p)
                if label:
                    mixed_ground_labels.add(label)
    assert minimum<=cap
    ground=sum((weight for r,weight in weighted.items() if energy(label_words[r])==minimum),Fraction())
    print(f"independent audit: {parent_words} native-ball probes, minimum {minimum} with {num_minima} words; "
          f"{len(weighted)} residue weights, sum {sum(weighted.values())}, physical ground mass {ground}")
    print(f"whole-audit counts {dict(checks)}")
    print(f"conditional pair erasure verified; max window-pair multiplicity "
          f"{max(map(len,grouped_amplitudes.values()))}")
    if mixed_ground_labels:
        # Under one signed rotation the even-half label of a native word
        # changes by -root. Each orbit visits 2n distinct nonzero residues.
        assert {(-root*r)%p for r in mixed_ground_labels}==mixed_ground_labels
        assert len(mixed_ground_labels)%(2*n)==0
        assert all(direct_weights[r]>=cap-minimum+1 and
                   energy(label_words[r])==minimum for r in mixed_ground_labels)
        assert mixed_ground_labels<=coherent_orbits<=whole_orbits
        assert spectra[0][minimum]==Fraction(len(mixed_ground_labels),len(whole_orbits))
        assert spectra[1][minimum]==Fraction(len(mixed_ground_labels),len(coherent_orbits))
        lower=Fraction(2*n*(cap-minimum+1),total)
        print(f"mixed minimum audit: {len(mixed_ground_labels)} labels; "
              f"one-orbit mass lower bound {lower}")
        print(f"distinct-label full-orbit ground fractions "
              f"{Fraction(len(mixed_ground_labels),len(whole_orbits))} (all splits), "
              f"{Fraction(len(mixed_ground_labels),len(coherent_orbits))} (alternating budget)")
        assert lower<=ground


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',nargs=3,type=int,default=(8,3217,279))
    parser.add_argument('--bounded-sections',action='store_true',
                        help="use both ends of every projected Gauss progression")
    parser.add_argument('--direct-support',action='store_true',
                        help="materialize short child lists and intersect on shared residues")
    parser.add_argument('--source-only',action='store_true',
                        help="run the direct physical preparation and omit independent audits")
    args=parser.parse_args()
    n,p,root=args.input
    if n<4 or n & (n-1) or not is_odd_prime(p) or pow(root,n,p)!=p-1:
        parser.error("expected dyadic degree >=4 and a primitive 2n-th root at an odd prime")
    if args.source_only and not args.direct_support:
        parser.error("--source-only requires --direct-support")
    if not args.source_only:
        arithmetic_checks()
    native_run(n,p,root,args.bounded_sections,args.direct_support,args.source_only)
