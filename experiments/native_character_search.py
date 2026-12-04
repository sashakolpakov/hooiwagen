"""Deterministic singleton congruence search on a signed integer energy shell.

Run with python3 native_character_search.py, alongside native_coarse_interval.py.
The solver never constructs the distinct-key sets used to express its bound.
They are enumerated separately only in the small exhaustive audit below.
"""
from math import gcd, isqrt
from random import Random

from native_coarse_interval import brute_words, digit_steps, interval_basis, live_pass


def valid(word, weights, modulus, target, budget):
    return (len(word) == len(weights)
            and sum(x*x for x in word) == budget
            and (sum(x*w for x,w in zip(word,weights))-target) % modulus == 0)


def shell_search(weights, modulus, target, budget, multiplier=1, require_nonzero=False):
    """Return an exact witness or None. The default multiplier is deterministic."""
    if modulus < 2 or budget < 0 or gcd(multiplier,modulus) != 1:
        raise ValueError("need a modulus >=2, a nonnegative budget and a unit multiplier")
    if require_nonzero and budget == 0:
        return None, {"passes":0, "max_generated":0, "max_live":0}
    slopes = [multiplier*w % modulus for w in weights]
    witnesses, stats = interval_basis(slopes,modulus,multiplier*target,1,budget,
                                      lambda _word:(1,),2,exact=True)
    if witnesses:
        assert len(witnesses) == 1
        assert valid(witnesses[0],weights,modulus,target,budget)
        return witnesses[0], stats
    return None, stats


def residue_sets(weights, modulus, budget):
    """All forward feasible residue sets, for proof audit only."""
    all_layers = [[set() for _ in range(budget+1)]]
    all_layers[0][0].add(0)
    for weight in weights:
        layer = [set() for _ in range(budget+1)]
        for e, previous in enumerate(all_layers[-1]):
            for x in range(-isqrt(budget-e),isqrt(budget-e)+1):
                layer[e+x*x].update((a+weight*x)%modulus for a in previous)
        all_layers.append(layer)
    return all_layers


def circular_distance_numerator(t, key, scale, modulus):
    # modulus times the circle distance at resolution scale.
    circumference = scale*modulus
    d = (modulus*t-scale*key) % circumference
    return min(d,circumference-d)


def check_widths(weights, modulus, target, budget, scalar, report):
    slopes=[scalar*w % modulus for w in weights]
    target=scalar*target % modulus
    prefix=residue_sets(slopes,modulus,budget)
    suffix=residue_sets(slopes[::-1],modulus,budget)[::-1]
    n=len(weights); h=min(n,budget)
    bottleneck=max(sum(min(len(prefix[i][e]),len(suffix[i][budget-e]))
                       for e in range(budget+1)) for i in range(n+1))
    pair_count=max(sum(len(prefix[i][e])*len(suffix[i][budget-e])
                       for e in range(budget+1)) for i in range(n+1))
    previous=None
    scale=1
    while True:
        steps=digit_steps(slopes,modulus,budget,scale)
        live,peak=live_pass(steps,modulus,target,1,budget,scale,previous,True)
        assert peak <= max(budget+1,(2*h+1)**2*bottleneck)
        for i,states in enumerate(live):
            for e in range(budget+1):
                cells=[t for cost,t in states if cost==e]
                P=prefix[i][e]; C=suffix[i][budget-e]
                assert len(cells) <= (2*h+1)*min(len(P),len(C))
                for t in cells:
                    assert any(2*circular_distance_numerator(t,a,scale,modulus)
                               <= min(e,i)*modulus for a in P)
                    assert any(2*circular_distance_numerator(t,target-c,scale,modulus)
                               <= (h+min(budget-e,n-i))*modulus for c in C)
        if not live[0] or scale >= 4*h*modulus:
            break
        previous=live
        scale*=2
    assert report["max_live"] <= (2*h+1)*bottleneck
    assert report["max_generated"] <= max(budget+1,(2*h+1)**2*bottleneck)
    return bottleneck,pair_count


def audit():
    rng=Random(29291)
    cases=[([1,2,4,8],17,0,4),([1,2,4,8],17,0,5),
           ([pow(191,i,337) for i in range(8)],337,0,5),
           ([pow(191,i,337) for i in range(8)],337,0,6),
           ([0]*8,97,0,6),([1,1,1,1,1,1],256,2,4),
           ([1],101,3,2),([],13,0,0),([],13,1,0),([],13,0,1)]
    for _ in range(35):
        p=rng.choice((2,3,7,8,17,21,41,257))
        cases.append(([rng.randrange(-p,p+1) for _ in range(rng.randrange(1,7))],
                      p,rng.randrange(p),rng.randrange(7)))
    runs=0
    for i,(ws,p,target,e) in enumerate(cases):
        words=list(brute_words(len(ws),e,True))
        hits={w for w in words if valid(w,ws,p,target,e)}
        units=[k for k in range(1,p) if gcd(k,p)==1]
        for scalar in sorted({1,units[rng.randrange(len(units))]}):
            word,report=shell_search(ws,p,target,e,scalar)
            assert (word is not None)==bool(hits)
            assert word is None or word in hits
            width,ds=check_widths(ws,p,target,e,scalar,report)
            assert width*width <= (e+1)*ds and ds <= len(words)
            if i<6 and scalar==1:
                print(f"n={len(ws)} modulus={p} B={e} words={len(words)} hits={len(hits)} "
                      f"distinct_pair_bound={ds} distinct_width={width} "
                      f"peak_generated={report['max_generated']} passes={report['passes']} "
                      f"witness={word}")
            if i==4:
                assert len(hits)==len(words)==3136 and ds==7 and width==7
            runs+=1
    assert shell_search([0]*3,17,0,0,require_nonzero=True)[0] is None
    print(f"{len(cases)} exhaustive shell/target comparisons, {runs} multiplier "
          "runs and every dyadic live-state distance bound passed")


if __name__=="__main__":
    audit()
