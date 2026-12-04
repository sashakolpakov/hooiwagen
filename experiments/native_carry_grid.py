"""Canonical high/low refinement of a raw signed target on an exact energy shell.

For Q=2^i, M=2^j and h=min(n,B), a word of energy B has raw score W and
rounded score U=sum round(Q*c*x/p). Keep |pU-Qy|<=hp and W=y mod M.
Fine feasibility implies coarse feasibility on either axis because each
nonzero digit contributes at most one to |U_(2Q)-2U_Q|. Every fine word
passes its complete parent's prefix guards. The terminal test and backward
trim give precisely the prefix groups on fine words, independently of parent.

A parent has <=K groups at each layer. A high child generates <=(2h+1)K
groups/layer, a low child <=2K. Centered native rows give |U_1|<=B, hence
the initial width is <=(B+1)(2B+1). A cell blocks only at K+1 backward-live
groups. All reachable siblings and both possible refinements remain eligible.
At 2QM>3hp all survivors have |W-y|<=3hp/(2Q)<M and therefore W=y.
Each raw lift costs O(log^2(2+hp)) cells, times O(n sqrt(B+1)) transitions
per unit of generated width with hashing; the centered row has <=B+1 raw
lifts. A failed route gives UNKNOWN unless another cell certifies emptiness
or an exact route produces a word. Native search checks every unruled lift.
"""
from argparse import ArgumentParser
from itertools import product
from math import gcd, isqrt
from random import Random


def steps_at(coeff, p, budget, q):
    alphabet = range(-isqrt(budget), isqrt(budget)+1)
    return [[(a, a*a, (2*q*a*c+p)//(2*p), a*c) for a in alphabet] for c in coeff]


def next_steps(state, steps, mask, budget):
    e, u, v = state
    for a, price, z, w in steps:
        if e + price <= budget:
            yield a, (e+price, u+z, (v+w) & mask)


def make_cell(coeff, p, budget, target, i, j, cap, parent, via):
    """The returned live sets are mathematically canonical regardless of parent."""
    q, m = 1 << i, 1 << j
    n, h = len(coeff), min(budget, len(coeff))
    steps = steps_at(coeff, p, budget, q)
    reached = [{(0, 0, 0)}]
    for layer, row in enumerate(steps, 1):
        if via == 'H':
            allowed = set()
            for e, u, v in parent[layer]:
                uncertainty = min(layer, e)
                allowed.update((e, 2*u+d, v) for d in range(-uncertainty, uncertainty+1))
        nxt = set()
        for state in reached[-1]:
            for _, dest in next_steps(state, row, m-1, budget):
                if via == 'H' and dest not in allowed:
                    continue
                if via == 'L':
                    e, u, v = dest
                    if (e, u, v & ((m >> 1)-1)) not in parent[layer]:
                        continue
                nxt.add(dest)
        reached.append(nxt)
    live = [set() for _ in reached]
    live[-1] = {s for s in reached[-1] if s[0] == budget and s[2] == target % m
                and abs(p*s[1]-q*target) <= h*p}
    peak_generated = max(map(len, reached))
    if len(live[-1]) > cap:
        return 'cap', None, peak_generated, None
    for a in reversed(range(n)):
        for state in reached[a]:
            if any(dest in live[a+1] for _, dest in next_steps(state, steps[a], m-1, budget)):
                live[a].add(state)
                if len(live[a]) > cap:
                    return 'cap', None, peak_generated, None
    if not live[0]:
        return 'empty', None, peak_generated, None
    if 2*q*m > 3*h*p:
        state = (0, 0, 0)
        word = []
        for a in range(n):
            digit, state = next((x, dest) for x, dest in next_steps(state, steps[a], m-1, budget)
                                if dest in live[a+1])
            word.append(digit)
        assert sum(x*x for x in word) == budget and sum(c*x for c,x in zip(coeff, word)) == target
        return 'found', live, peak_generated, tuple(word)
    return 'live', live, peak_generated, None


def grid(coeff, p, budget, target, cap, mode='both'):
    if p < 2 or budget < 0 or cap < 1 or mode not in ('both','high','low'):
        raise ValueError('invalid grid parameters')
    final_depth = (3*min(budget,len(coeff))*p//2).bit_length()
    stats = dict(cells=0, blocked=0, peak_live=0, peak_generated=0)
    frontier = {(0,0): (None, '', '')}
    for depth in range(final_depth+1):
        following = {}
        for (i,j), (parent, via, route) in frontier.items():
            status, live, peak, word = make_cell(coeff, p, budget, target, i, j, cap, parent, via)
            stats['cells'] += 1
            stats['peak_generated'] = max(stats['peak_generated'], peak)
            if status == 'cap':
                stats['blocked'] += 1
                continue
            if live is not None:
                stats['peak_live'] = max(stats['peak_live'], max(map(len, live)))
            if status != 'live':
                stats['route'] = route
                return status, word, stats
            # One reachable parent suffices for a canonical child; sibling CAPs stay local.
            if mode != 'low':
                following.setdefault((i+1,j), (live, 'H', route+'H'))
            if mode != 'high':
                following.setdefault((i,j+1), (live, 'L', route+'L'))
        if not following:
            break
        frontier = following
    return 'unknown', None, stats


def raw_targets(coeff, p, target, budget):
    # Attained integer extrema over the exact physical shell also exclude dead shells.
    ext = {0: (0,0)}
    for c in coeff:
        nxt = {}
        for e,(lo,hi) in ext.items():
            for a in range(-isqrt(budget-e), isqrt(budget-e)+1):
                dest = e+a*a
                lower, upper = lo+c*a, hi+c*a
                if dest in nxt:
                    lower, upper = min(lower,nxt[dest][0]), max(upper,nxt[dest][1])
                nxt[dest] = (lower,upper)
        ext = nxt
    if budget not in ext:
        return ()
    lo, hi = ext[budget]
    return range(lo+(target-lo)%p, hi+1, p)


def native(n, p, omega, budget, cap, mode='both', multiplier=1, order='forward', target=0):
    if (n < 1 or n & (n-1) or p <= 2 or p % 2 == 0 or
        pow(omega, n, p) != p-1 or gcd(multiplier,p) != 1):
        raise ValueError('invalid native root or gauge')
    sites = tuple(range(n))
    if order == 'reverse':
        sites = sites[::-1]
    elif order != 'forward':
        raise ValueError('invalid physical order')
    coeff = [((multiplier*pow(omega,k,p)+p//2) % p)-p//2 for k in sites]
    totals = dict(raw_charts=0, cells=0, blocked=0, peak_live=0, peak_generated=0)
    unknown = False
    for y in raw_targets(coeff, p, multiplier*target, budget):
        status, word, info = grid(coeff, p, budget, y, cap, mode)
        totals['raw_charts'] += 1
        for k in ('cells','blocked'):
            totals[k] += info[k]
        for k in ('peak_live','peak_generated'):
            totals[k] = max(totals[k],info[k])
        if status == 'found':
            natural = [0]*n
            for k,a in zip(sites,word):
                natural[k] = a
            assert (sum(a*pow(omega,k,p) for k,a in enumerate(natural))-target)%p == 0
            totals.update(winning_raw=y, route=info['route'])
            return 'found', tuple(natural), totals
        unknown |= status == 'unknown'
    return ('unknown' if unknown else 'empty'), None, totals


def brute(n,budget):
    if n == 0:
        if budget == 0:
            yield ()
        return
    for x in range(-isqrt(budget),isqrt(budget)+1):
        for tail in brute(n-1,budget-x*x):
            yield (x,)+tail


def audit():
    rng = Random(98420)
    checks = 0
    canonical_checks = 0
    for _ in range(54):
        n, p = rng.randrange(1,6), rng.randrange(2,31)
        budget = rng.randrange(0,7)
        coeff = [rng.randrange(-p,p+1) for _ in range(n)]
        words = list(brute(n,budget))
        target = (sum(a*b for a,b in zip(rng.choice(words),coeff)) if words and rng.randrange(2)
                  else rng.randrange(-2*p,2*p+1))
        true = {w for w in words if sum(a*b for a,b in zip(w,coeff)) == target}
        for cap,mode in product((1,1000),('high','low','both')):
            status, word, _ = grid(coeff,p,budget,target,cap,mode)
            if status == 'found':
                assert word in true
            elif status == 'empty':
                assert not true
            else:
                assert cap == 1
            checks += 1
        # Directly check every state against full physical words for one two-parent cell.
        i,j = 1,1
        if 2*(1 << (i+j)) <= 3*min(n,budget)*p:
            size = 10000
            raw = make_cell(coeff,p,budget,target,0,0,size,None,'')
            if raw[0] == 'live':
                parents = [make_cell(coeff,p,budget,target,1,0,size,raw[1],'H'),
                           make_cell(coeff,p,budget,target,0,1,size,raw[1],'L')]
                if all(result[0] == 'live' for result in parents):
                    a = make_cell(coeff,p,budget,target,i,j,size,parents[0][1],'L')
                    b = make_cell(coeff,p,budget,target,i,j,size,parents[1][1],'H')
                    assert a[:2] == b[:2]
                    expected = [set() for _ in range(n+1)]
                    for w in words:
                        path = [(0,0,0)]
                        for c,x in zip(coeff,w):
                            e,u,v = path[-1]
                            path.append((e+x*x,u+(4*c*x+p)//(2*p),(v+c*x)%2))
                        _,u,v = path[-1]
                        if v == target % 2 and abs(p*u-2*target)<=min(n,budget)*p:
                            for layer,state in zip(expected,path):
                                layer.add(state)
                    assert a[1] == (expected if expected[0] else None)
                    canonical_checks += 1
    assert canonical_checks > 0
    print('independent exhaustive checks:',checks,'grid decisions,',
          canonical_checks,'two-parent comparisons of every live group')


def native_audit():
    fixtures = [(16,97,19,3,26,'forward'),(16,1153,194,4,86,'reverse')]
    for n,p,omega,budget,cap,order in fixtures:
        weights = [pow(omega,i,p) for i in range(n)]
        counts = [sum(sum(a*c for a,c in zip(w,weights))%p==0 for w in brute(n,e))
                  for e in range(1,budget+1)]
        assert counts[:-1] == [0]*(budget-1) and counts[-1] > 0
        for mode in ('high','low','both'):
            answers = [native(n,p,omega,e,cap,mode,7,order) for e in range(1,budget+1)]
            statuses = [s for s,_,_ in answers]
            assert statuses[:-1] == ['empty']*(budget-1)
            assert statuses[-1] == ('found' if mode=='both' else 'unknown')
            print('native:',n,p,omega,'A=7',order,'cap',cap,mode,statuses)
            if mode == 'both':
                _, w, info = answers[-1]
                assert sum(x*x for x in w)==budget and sum(a*c for a,c in zip(w,weights))%p==0
                print('word',w,'exhaustive shell counts',counts,info)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__.splitlines()[0])
    for name in ('n','p','omega','budget','cap'):
        parser.add_argument('--'+name,type=int)
    parser.add_argument('--multiplier',type=int,default=1)
    parser.add_argument('--target',type=int,default=0)
    parser.add_argument('--order',choices=('forward','reverse'),default='forward')
    parser.add_argument('--mode',choices=('both','high','low'),default='both')
    opts = parser.parse_args()
    required = [getattr(opts,k) for k in ('n','p','omega','budget','cap')]
    if all(v is None for v in required):
        audit()
        native_audit()
    elif any(v is None for v in required):
        parser.error('supply --n, --p, --omega, --budget, and --cap together')
    else:
        print(native(*required,opts.mode,opts.multiplier,opts.order,opts.target))
