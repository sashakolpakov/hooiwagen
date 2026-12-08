"""Fixed modulus 2/4 CVP, with exhaustive residue CVP and Hadamard controls."""

from fractions import Fraction as F
from itertools import combinations, product


def layout(s, rows, sites=None, centers=None, n=None):
    sites = sites or [j+(2*s+1)*j*j for j in range(1, s+1)]
    A = max(sites)
    centers = centers or [(2*A+1)*(i+1) for i in range(len(rows))]
    n = n or 1 << (max(centers)+A).bit_length()
    H = {c-sites[j]: sign for c, row in zip(centers, rows) for j, sign in row}
    support = {c+x-sites[j] for c, row in zip(centers, rows)
               for j, _ in row for x in sites}
    assert len(H) == sum(map(len, rows))
    assert len(support) == sum(1+len(row)*(s-1) for row in rows)
    assert min(H) >= 0 and max(support) < n
    return sites, centers, n, H, support


def sparse_product(H, cents):
    out = {}
    for k, h in H.items():
        for i, x in cents.items():
            out[i+k] = out.get(i+k, 0) + h*x
    return out


def truth(spins, rows):
    return all(abs(sum(spins[j]*v for j, v in row)) == 1 for row in rows)


def check_nae(rows, s):
    sites, centers, n, H, support = layout(s, rows)
    yes = 0
    for spin in product((-1, 1), repeat=s):
        v = sparse_product(H, dict(zip(sites, spin)))
        accepted = v.keys() == support and all(x % 8 in (1, 7) for x in v.values())
        assert accepted == truth(spin, rows)
        yes += accepted
    W = s+len(support)
    switch = 1+sum(x*x for x in H.values())
    assert F(W, 4) > switch
    print(f"NAE: {s} variables, {len(rows)} clauses, n={n}, {yes} attaining words; "
          f"floor={F(W,4)}, homogeneous switch={switch}")
    return yes


def high_tap_switch(rows, s):
    sites, centers, n, H, support = layout(s, rows)
    modulus = 256
    # A half-modulus shift at a tap contributes the same amount for + and -
    # input spins, so one common affine offset retains every satisfying word.
    inflated = {k: h + (modulus//2 if j % 2 == 0 else 0)
                for j,(k,h) in enumerate(sorted(H.items()))}
    changes = {k: H[k]-inflated[k] for k in H}
    offset = sparse_product(changes,dict.fromkeys(sites,1))
    covered = []
    for spins in product((-1,1),repeat=s):
        out = sparse_product(inflated,dict(zip(sites,spins)))
        if all((out[i]+offset[i]) % modulus in (1,modulus-1) for i in support):
            covered.append(spins)
    assert len(covered) and all(truth(spins,rows) for spins in covered)
    changing = [i for i in range(s) if len({w[i] for w in covered}) == 2]
    assert len(changing) >= 2
    G = {k: (2*value+modulus//2) % modulus - modulus//2 for k,value in inflated.items()}
    assert set(G.values()) <= {-2,0,2}
    for h in G.values():
        assert h % 2 == 0
    cost = 4 + sum(h*h for h in G.values())
    assert cost <= 4*(1+3*len(rows)) < s+len(support)
    print(f"q={modulus}, inflated sparse tap: {len(covered)} assignments, "
          f"{len(changing)} changing spins, homogeneous switch={cost}, signed floor={s+len(support)}")


def dense_product(H, u, q):
    n = len(u)
    out = [0]*n
    for k, h in H.items():
        for i, v in enumerate(u):
            out[(i+k) % n] += h*v*(1 if i+k < n else -1)
    return tuple(x % q for x in out)


def closest2(residue, target, q, den):
    # Squared physical error multiplied by den², minimized over the coset.
    x = (residue*den - target) % (den*q)
    return min(x, den*q-x)**2


def cvp_four():
    row = [[(0,1), (1,1), (2,1)]]
    sites, centers, n, H, support = layout(3, row, [0,1,3], [3], 8)
    baseline = dict.fromkeys(sites, 1)
    V0 = sparse_product(H, baseline)
    tv = [-V0.get(i,0) for i in range(n)]  # targets scaled by two
    scenarios = [()] + list(product((-1,1), repeat=3))
    tu = {pins: [((pins[sites.index(i)]-1) if pins else -1) if i in sites else 0
                 for i in range(n)] for pins in scenarios}
    best = dict.fromkeys(scenarios, 10**6)
    for u in product(range(4), repeat=n):
        v = dense_product(H, u, 4)
        right = sum(closest2(r,t,4,2) for r,t in zip(v,tv))
        for key, ts in tu.items():
            cost = right + sum(closest2(r,t,4,2) for r,t in zip(u,ts))
            best[key] = min(best[key],cost)
    for pins in scenarios:
        floor = len(support) + (0 if pins else len(sites))
        assert (best[pins] == floor) == (not pins or truth(pins,row))
    print(f"q=4 unrestricted CVP: {4**n} input residues at each of 9 half-grid targets; "
          f"4 times distance² ranges from {min(best.values())} to {max(best.values())}")


def maxcut(graph, s):
    return max(sum(bits[i] != bits[j] for i,j in graph)
               for bits in product(range(2), repeat=s))


def check_binary(all_residues):
    s = 2 if all_residues else 4
    pairs = list(combinations(range(s), 2))
    rows = [[(i,1),(j,1)] for i,j in pairs]
    params = ([0,1], [2], 4) if all_residues else (None,None,None)
    sites, centers, n, H, support = layout(s, rows, *params)
    den = 4*(len(rows)+1)
    data = {}
    if all_residues:
        for u in product(range(2),repeat=n):
            data[u] = dense_product(H,u,2)
    for mask in product(range(2),repeat=len(rows)):
        edge_centers = {c for c, present in zip(centers,mask) if present}
        graph = [edge for edge, present in zip(pairs,mask) if present]
        floor = (s+len(support)-len(graph))*(den//2)**2 + len(graph)*(den//2-1)**2
        predicted = floor + 2*den*(len(graph)-maxcut(graph,s))
        if all_residues:
            t1 = [den//2 if i in sites else 0 for i in range(n)]
            t2 = [(den//2+int(i in edge_centers)) if i in support else 0 for i in range(n)]
            best = min(sum(closest2(r,t,2,den) for r,t in zip(u+v,t1+t2))
                       for u,v in data.items())
        else:
            best = 10**30
            for bits in product(range(2), repeat=s):
                vals = sparse_product(H,dict(zip(sites,bits)))
                cost = s*(den//2)**2
                for i in support:
                    target = den//2+int(i in edge_centers)
                    cost += ((vals[i] % 2)*den-target)**2
                best = min(best,cost)
        assert best == predicted
    scope = "all ambient input residues" if all_residues else "all on-layout assignment residues"
    print(f"q=2 Max Cut: n={n}, {2**len(rows)} graph masks, {scope}")


def hadamard():
    n = 4
    H = {0:1,1:1}
    images = set()
    for u in product(range(8),repeat=n):
        hu = dense_product(H,u,8)
        for z in product((0,4),repeat=n):
            v = tuple((a+b)%8 for a,b in zip(hu,z))
            x = tuple((a+b)%8 for a,b in zip(u,v))
            y = tuple((a-b)%8 for a,b in zip(u,v))
            images.add((x,y))
    responses = dict(images)
    assert len(responses) == len(images) == 8**n
    h = {i:a for i,a in enumerate(responses[1,0,0,0])}
    assert all(dense_product(h,x,8) == y for x,y in images)
    for x,y in images:
        assert all((a-b)%2 == 0 for a,b in zip(x,y))
        u = tuple((a+b)//2 for a,b in zip(x,y))
        v = tuple((a-b)//2 % 4 for a,b in zip(x,y))
        assert dense_product(H,u,4) == v
    print(f"Hadamard: all {len(images)} mod-8 image words and inverse mod-4 congruences")


def universal_clause():
    def nae(a,b,c):
        return a != b or b != c
    def or3(a,b,c):
        return any(nae(a,b,t) and nae(1-t,c,0) for t in (0,1))
    def or4(a,b,c,d):
        return any(or3(a,b,z) and or3(1-z,c,d) for z in (0,1))
    for e,a,b,c in product((0,1), repeat=4):
        assert (or4(1-e,a,b,c) and or4(1-e,1-a,1-b,1-c)) == (not e or nae(a,b,c))
    print("Universal target-only clause: all 16 activation/assignment combinations")


if __name__ == "__main__":
    fano = [[(i,1) for i in triple] for triple in
            [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]]
    assert check_nae(fano,7) == 0
    assert check_nae(fano[:-1],7) > 0
    high_tap_switch(fano[:-1],7)
    cvp_four()
    check_binary(True)
    check_binary(False)
    hadamard()
    universal_clause()
