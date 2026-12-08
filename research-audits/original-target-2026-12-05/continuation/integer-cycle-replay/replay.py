"""Independent physical-ball, min-plus and half-word checks of the signed integer cycle."""
from collections import defaultdict
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
HERE=Path(__file__).resolve().parent

def small_ball(n,cap):
    if n==0:
        yield ();return
    for a in range(-isqrt(cap),isqrt(cap)+1):
        for b in small_ball(n-1,cap-a*a):yield (a,)+b

def norm(v):return sum(a*a for a in v)

def price(z,h):
    m=1+h*h
    r=(h*z+m//2)%m-m//2
    q,rem=divmod(z*z+r*r,m);assert rem==0
    return q

def eval_at(z,t):return sum(a*t**j for j,a in enumerate(z))

def cycle(z,t):
    n=len(z);q=t**n+1
    a,rem=divmod(eval_at(z,t),q);assert rem==0
    u=[0]*n;u[-1]=a
    for i in range(n-1,0,-1):u[i-1]=t*u[i]-z[i]
    assert z==tuple(t*c-(u[i-1] if i else -u[-1]) for i,c in enumerate(u))
    return tuple(u)

def raw_reference(n,t,h,cap):
    q=t**n+1;tested=accepted=0
    lowest={};raw_mu=None
    for word in small_ball(2*n,cap):
        tested+=1
        x=word[:n];y=word[n:]
        if (eval_at(x,t)+h*eval_at(y,t))%q:continue
        accepted+=1;e=norm(word);z=tuple(a+h*b for a,b in zip(x,y))
        lowest[z]=min(e,lowest.get(z,e))
        if e:raw_mu=min(e,raw_mu or e)
    return lowest,tested,accepted,raw_mu

def alphabet(h,cap):
    costs={}
    for x,y in small_ball(2,cap):
        z=x+h*y;cost=x*x+y*y
        costs[z]=min(costs.get(z,cost),cost)
    assert all(price(z,h)==v for z,v in costs.items())
    return sorted(costs.items())

def half_words(b,alpha,cap):
    def visit(v,e):
        if len(v)==b:
            yield v,e;return
        for z,cost in alpha:
            if e+cost<=cap:yield from visit(v+(z,),e+cost)
    yield from visit((),0)

def meet(n,t,h,cap,alpha):
    q=t**n+1;b=n//2
    halves=list(half_words(b,alpha,cap))
    store=defaultdict(list);cheapest={};allwords={}
    for v,e in halves:
        r=(-t**b*eval_at(v,t))%q;store[r].append((v,e))
        j=r,any(v);cheapest[j]=min(cheapest.get(j,(e,v)),(e,v))
    counts=dict(half_words_per_side=len(halves),right_residues=len(store),
                cheapest_right_residue_flags=len(cheapest),candidate_complete_pairs=0,
                pricing_right_lookups=0,pricing_matches=0)
    best=None;winner=None
    for v,e in halves:
        r=eval_at(v,t)%q
        # The optimizer runs two lookups and never materializes the list of completions.
        for nonzero in (False,True):
            if not nonzero and not any(v):continue
            counts['pricing_right_lookups']+=1
            if z:=cheapest.get((r,nonzero)):
                counts['pricing_matches']+=1
                total=e+z[0]
                if total<=cap and (best is None or total<best):
                    best=total;winner=v+z[1]
        # Separate enumeration validates the entire ball and all ties.
        for w,f in store.get(r,()):
            counts['candidate_complete_pairs']+=1
            if e+f<=cap:allwords[v+w]=e+f
    assert best==min(e for z,e in allwords.items() if any(z))
    assert allwords[winner]==best
    return allwords,best,counts

def transfer(n,t,alpha,cap,radius,seam):
    indices=range(-radius,radius+1)
    edges={i:[((i+d)//t,e) for d,e in alpha if (i+d)%t==0 and abs((i+d)//t)<=radius] for i in indices}
    best=None;visited=relax=0
    for start in indices:
        states={(start,False):0}
        for site in range(n):
            after={}
            for (u,used),v in states.items():
                visited+=1
                for a,c in edges[u]:
                    relax+=1
                    if v+c>cap:continue
                    key=(a,used or a!=0)
                    after[key]=min(after.get(key,cap+1),v+c)
            states=after
        v=states.get((seam*start,True))
        if v is not None:best=min(best or v,v)
    return {'best':best,'initial_states':len(indices),'local_tests':len(indices)*len(alpha),
            'affordable_directed_edges':sum(map(len,edges.values())),'visited_states':visited,
            'attempted_relaxations':relax}

def case(n,t,h,cap):
    q=t**n+1;R=isqrt((1+h*h)*cap)//(t-1)
    raw,tested,accepted,mu=raw_reference(n,t,h,cap)
    alpha=alphabet(h,cap);allwords,best,counts=meet(n,t,h,cap,alpha)
    assert raw==allwords
    solved={z:cycle(z,t) for z in allwords}; assert all(max(map(abs,u))<=R for u in solved.values())
    win=[u for z,u in solved.items() if any(z) and raw[z]==best]
    assert all(sum(price(t*a-(u[i-1] if i else -u[-1]),h) for i,a in enumerate(u))==best for u in win)
    d={'n':n,'t':t,'Q':q,'h':h,'T':cap,'R':R,'interval_size':2*R+1,
       'unpruned_dense_matrix_entries':(2*R+1)**2,'physical_ball_candidates':tested,
       'physical_accepted_including_zero':accepted,'distinct_affordable_cycles':len(solved),
       'physical_minimum_all_nonzero_pairs':mu,'physical_minimum_nonzero_image':best,
       'cycle_minimum':best,'cycle_minimizers':len(win),'alphabet_size':len(alpha),
       'distinct_last_site_over_all_affordable_cycles':len({u[-1] for u in solved.values()}),
       'max_abs_state_range_among_winners':[min(max(map(abs,u)) for u in win),max(max(map(abs,u)) for u in win)],
       'winning_cycles':sorted(win),'meet':counts}
    if R<=128:
        neg=transfer(n,t,alpha,cap,R,-1);assert neg['best']==best;d['sparse_transfer']=neg
        d['unsigned_seam_control_minimum']=transfer(n,t,alpha,cap,R,1)['best']
    else:d['sparse_transfer']={'skipped':'frozen interval-radius limit 128'}
    return d

def run():
    m=json.loads((HERE/'manifest.json').read_text())
    assert all(sha256((HERE/f).read_bytes()).hexdigest()==h for f,h in m['source_hashes'].items())
    protocol=json.loads((HERE/'protocol.json').read_text())
    cases=[case(*c) for c in protocol['literal_controls']]
    for n,t in protocol['growing_carry_controls']:
        h=(t**n+2)//2-t
        cases.append(case(n,t,h,9))
    out={'manifest_sha256':sha256((HERE/'manifest.json').read_bytes()).hexdigest(),'cases':cases}
    (HERE/'result.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':run()
