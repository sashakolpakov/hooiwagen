"""Exact small-instance checks of radix-filtration SVP. Standard Python only."""
from itertools import product
from math import gcd, isqrt


def ball(dim, bound):
    """All integer vectors in a squared Euclidean ball, priced and sorted."""
    def visit(w, remaining):
        if len(w) == dim:
            yield bound-remaining,w
            return
        for t in range(-isqrt(remaining),isqrt(remaining)+1):
            yield from visit(w+(t,),remaining-t*t)
    return sorted(visit((),bound))


def phi(A, z):
    r = len(A)
    return tuple(z[i]-sum(a*y for a,y in zip(row,z[r:])) for i,row in enumerate(A))


def local_mu(A, m):
    r = len(A)
    # Each coordinate vector times m, and the reduced columns (A_j,e_j),
    # are nonzero local vectors, giving a finite upper bound.
    cap = min([m*m]+[1+sum(min(a[j]%m,(-a[j])%m)**2 for a in A) for j in range(r)])
    return next(cost for cost,z in ball(2*r,cap)
                if cost and all(t%m==0 for t in phi(A,z)))


def syndrome_dp(n,b,q,A,cap):
    """Independent modulo-q DP in forward site order; only states below cap."""
    zero = (0,)*len(A)
    # For each full syndrome and nonzero flag, retain price and multiplicity.
    table = {(zero,False):(0,1)}
    digits = [(cost,phi(A,z)) for cost,z in ball(2*len(A),cap)]
    for i in range(n):
        nxt = {}
        weight = pow(b,i,q)
        for (state,used),(old,count) in table.items():
            for cost,h in digits:
                price = old+cost
                if price>cap:
                    break
                syndrome = tuple((s+weight*t)%q for s,t in zip(state,h))
                key = syndrome,used or cost>0
                if key not in nxt or price<nxt[key][0]:
                    nxt[key] = price,count
                elif price==nxt[key][0]:
                    nxt[key] = price,count+nxt[key][1]
        table = nxt
    return table[zero,True]


def filtration(n,b,q,A):
    """Search all branches within R, ordered by cheapest extendable symbol."""
    r = len(A)
    t = q//gcd(q,b**(n-1))
    g = gcd(t,b)
    c = q//gcd(q,b**n)
    assert t==g*c
    lam2,R2 = local_mu(A,g),local_mu(A,t)
    assert lam2<=R2<=c*c*lam2
    deviation_limit = 4*R2//lam2
    candidates = [(cost,z,phi(A,z)) for cost,z in ball(2*r,R2)]
    choices = {}
    for i in range(n):
        m = q if i==n-1 else gcd(q,b**(i+1))
        unit = pow(b,i,m)
        buckets = {}
        for cost,z,h in candidates:
            key = tuple(unit*v%m for v in h)
            buckets.setdefault(key,[]).append((cost,z,h))
        choices[i] = m,buckets
    best = R2
    count = 0
    sites, deviations = set(),set()

    def search(i, prefix, energy, used, changed):
        nonlocal best,count,sites,deviations
        if i==n:
            if used:
                if energy<best:
                    best,count,sites,deviations = energy,0,set(),set()
                count += 1
                sites.add(used)
                deviations.add(changed)
            return
        modulus, buckets = choices[i]
        key = tuple(-v%modulus for v in prefix)
        for index,(cost,z,h) in enumerate(buckets.get(key,())):
            if energy+cost>best:
                break
            new_changed = changed+bool(index)
            if index:
                assert 4*cost>=lam2
            if new_changed<=deviation_limit:
                prefix2 = tuple((v+b**i*d)%q for v,d in zip(prefix,h))
                search(i+1,prefix2,energy+cost,used+(cost>0),new_changed)

    search(0,(0,)*r,0,0,0)
    assert count and (best,count)==syndrome_dp(n,b,q,A,R2)
    if c==1:
        assert sites=={1} and best==lam2
        # Count independently by site, including earlier sites that tie.
        local_words = [h for cost,_,h in candidates if cost==best]
        direct = sum(all((b**i*v)%q==0 for v in h)
                     for i in range(n) for h in local_words)
        assert direct==count
    return best,count,sites,deviations,g,c,R2


def main():
    pure = mixed = 0
    # Includes n=1, q=1, coprime/noncoprime b and q, and arbitrary A modulo q.
    for n,b,q in product(range(1,4),range(2,5),range(1,13)):
        for a in range(q):
            result = filtration(n,b,q,((a,),))
            if result[5]==1:
                pure += 1
            else:
                mixed += 1
    print(f'scalar sweep: {pure} dividing cases and {mixed} residual cases; '
          'all minima and full multiplicities match syndrome DP')
    for n,b,q,A,expected in [
            (3,4,64,((1,1),(1,-1)),(3,12,{1})),
            (2,4,48,((5,2),(3,5)),(5,2,{2})),
            (3,2,40,((5,2),(3,5)),(4,2,{3})),
            (3,3,21,((5,),),(2,2,{2}))]:
        mu,ways,sites,changes,g,c,R2 = filtration(n,b,q,A)
        assert (mu,ways,sites)==expected
        print(f'n={n}, b={b}, q={q}, A={A}: g={g}, c={c}, local cap²={R2}, '
              f'mu={mu}, ties={ways}, occupied sites={sorted(sites)}, '
              f'deviations={sorted(changes)}')


if __name__=='__main__':
    main()
