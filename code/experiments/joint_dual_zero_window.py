"""Two native dual views select a shared zero window before the physical search."""

from collections import Counter
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt

from flint import fmpz_mat, fmpz_poly

from bounded_overlap_diamonds import Physical
from exact_svp import ldl
from folded_anchor_windows import energy, evaluate, integer_rows, native_basis
from native_failed_response import ball
from native_full_lane_join import calibrated_rows, kernel_incumbent, matmul, transpose


def rotations(row):
    seq = [tuple(row)]
    for _ in range(1,len(row)):
        seq.append((-seq[-1][-1],)+seq[-1][:-1])
    return tuple(seq)


def signed_orbit(row):
    pos = rotations(row)
    return pos+tuple(tuple(-v for v in t) for t in pos)


def input_sources(rows):
    vectors = list(rows)
    for x,y in combinations(rows,2):
        for sign in (-1,1):
            vectors.append(tuple(a+sign*b for a,b in zip(x,y)))
    return sorted({min(signed_orbit(v)) for v in vectors if any(v)})


def definite(mat, stats):
    stats["matrix comparisons"] += 1
    a = mat.tolist()
    for d in range(1,len(a)+1):
        stats["leading determinants"] += 1
        if fmpz_mat([r[:d] for r in a[:d]]).det() <= 0:
            return False
    return True


def cheapest_proxy(orbit, native, p, stats):
    # Test the first two complete nonzero integer reading grades. Every array
    # at those grades has a unique rational physical inverse before membership.
    values = native * fmpz_mat(orbit).transpose()
    assert all(v%p==0 for v in values.entries())
    image = [[int(v)//p for v in row] for row in values.tolist()]
    inverse = Physical(integer_rows(native),image)
    n = len(orbit)
    for grade in (1,2):
        costs = []
        for sites in combinations(range(n),grade):
            for signs in product((-1,1),repeat=grade):
                arr = [0]*n
                for i,s in zip(sites,signs):
                    arr[i] = s
                stats["individual inverse tests"] += 1
                result = inverse.probe(arr,False)
                if result is not None:
                    word,order = result
                    assert order==1
                    costs.append(energy(word))
        if costs:
            stats["individual shells resolved"] += 1
            return grade,min(costs),len(costs)
    return None


def canonical_sites(sites, n):
    return min(tuple(sorted((j+a)%n for j in sites)) for a in range(n))


def kernel(rows, checks):
    h,change = (rows*fmpz_mat(checks).transpose()).hnf(transform=True)
    return [r for r,test in zip((change*rows).tolist(),h.tolist()) if not any(test)]


def leaf_words(native, checks, cap, work_budget):
    raw = kernel(native,checks)
    if not raw:
        return 0,0,set()
    basis = integer_rows(fmpz_mat(raw).lll(delta=.99))
    gram = matmul(basis,transpose(basis))
    # Charge Gram-Schmidt coordinate intervals before starting each sphere.
    # At each level every interval has length <= 2 sqrt(cap / diagonal[i]).
    _,diagonal = ldl(gram)
    product_bound = total_bound = 1
    for d in reversed(diagonal):
        width_sq = Fraction(4*cap,d)
        product_bound *= 1+isqrt(width_sq.numerator//width_sq.denominator)
        total_bound += product_bound
    if total_bound > work_budget:
        return len(basis),total_bound,None
    coefs,nodes = ball(gram,(0,)*len(basis),Fraction(cap))
    assert nodes<=total_bound
    words = {tuple(sum(t*v[i] for t,v in zip(z,basis)) for i in range(len(basis[0])))
             for z in coefs if any(z)}
    return len(basis),nodes,words


def run(n):
    p,omega = {8:(3217,279),16:(1153,194)}[n]
    weights = [pow(omega,i,p) for i in range(n)]
    cap = energy(kernel_incumbent(p,weights))
    native = fmpz_mat(native_basis(n,p,omega))
    ident = fmpz_mat([[int(i==j) for i in range(n)] for j in range(n)])
    catalogue = input_sources(calibrated_rows(p,weights))
    single_stats = Counter()
    # Positive-definite test of an individual spectral envelope is input only.
    # The expensive joint tests then use actually failed individual minima.
    failing = {}
    for row in catalogue:
        orbit = rotations(row)
        frame = fmpz_mat(orbit)
        if not definite(n*p*p*ident-cap*(frame.transpose()*frame),single_stats):
            continue
        single_stats["spectrally eligible"] += 1
        shell = cheapest_proxy(orbit,native,p,single_stats)
        if shell is not None and shell[1] > cap:
            failing[row] = shell
    print("native",n,p,omega,"initial cap",cap,"catalogue",len(catalogue),
          "complete individual search",dict(single_stats),"failed individual shells",len(failing),
          flush=True)
    if len(failing)<2:
        print("No pair of failed individual shells was acquired.")
        return

    joint_stats = Counter()
    choices = []
    for x,y in combinations(failing,2):
        a = fmpz_mat(rotations(x))
        for shift, first in enumerate(rotations(y)):
            b = fmpz_mat(rotations(first))
            diag = 2*(a.transpose()*a+b.transpose()*b)
            cross = a.transpose()*b+b.transpose()*a
            for k in (-1,0,1):
                joint_stats["candidate forms"] += 1
                score = diag+k*cross
                if n>8:
                    # For a real symmetric H, (tI-H) is positive definite iff
                    # every coefficient of det((X+t)I-H) is strictly positive.
                    polynomial = (cap*score).charpoly()
                    joint_stats["characteristic polynomials"] += 1
                # Nonzero (u,v) costs at least 1 in u²+k uv+v².
                # Seek the first L with score sum < L on all physical words <= cap.
                lo,hi = 0,n+1
                while hi-lo>1:
                    mid = (lo+hi)//2
                    if n>8:
                        shifted = polynomial(fmpz_poly([2*mid*p*p,1]))
                        passed = all(v>0 for v in shifted.coeffs())
                        joint_stats["exact polynomial comparisons"] += 1
                    else:
                        passed = definite(2*mid*p*p*ident-cap*score,joint_stats)
                    if passed:
                        hi = mid
                    else:
                        lo = mid
                if hi<=n:
                    choices.append((hi,x,y,shift,k))
    if not choices:
        print("All joint forms failed.",dict(joint_stats))
        return
    threshold,x,y,shift,k = min(choices)
    minimum_zeros = n-(threshold-1)
    ox,oy = rotations(x),rotations(rotations(y)[shift])
    print("blind joint selection",dict(joint_stats),"passing forms",len(choices),
          "winning rows",x,y,"individual (reading minimum, physical minimum, multiplicity)",
          failing[x],failing[y],"relative shift",shift,"mixed coefficient",k,flush=True)
    if comb(n,minimum_zeros)>16000:
        print("Passed the joint test at threshold",threshold,"with",minimum_zeros,
              "mandatory common zeros; exceeded the 16000 raw-pattern budget.")
        return
    # Every affordable orbit has at least one of these exact, simultaneous
    # zero patterns. Use every cyclic shape and no knowledge of the ground.
    raw_patterns = list(combinations(range(n),minimum_zeros))
    patterns = sorted({canonical_sites(t,n) for t in raw_patterns})
    physical = set()
    stats = Counter()
    ranks = Counter()
    for shape in patterns:
        checks = [row for j in shape for row in (ox[j],oy[j])]
        rank,nodes,hits = leaf_words(native,checks,cap,200000-stats["section enumeration nodes"])
        if hits is None:
            print("Input pattern",shape,"has rank",rank,"and node upper bound",nodes,
                  "beyond the remaining 200000-node budget.",dict(stats))
            return
        ranks[rank] += 1
        stats["section enumeration nodes"] += nodes
        stats["section hits with multiplicity"] += len(hits)
        for word in hits:
            assert evaluate(word,omega,p)==0 and 0<energy(word)<=cap
            physical.update(signed_orbit(word))
    # Rank <-> physical word prep map is frozen before the independent sphere audit.
    source = tuple(sorted(physical))
    inverse = {w:i for i,w in enumerate(source)}
    assert all(inverse[w]==i for i,w in enumerate(source))
    best = min(map(energy,source))
    ground = tuple(w for w in source if energy(w)==best)
    energy_spectrum = Counter(map(energy,source))
    print("strict joint energy threshold",threshold,"forced common zero sites",minimum_zeros,
          "raw zero subsets",len(raw_patterns),"cyclic shapes",len(patterns),"leaf ranks",dict(ranks),
          "work",dict(stats),"physical source",dict(sorted(energy_spectrum.items())),
          "uniform ground mass before optimizing",Fraction(len(ground),len(source)))
    ambient,nodes = ball(integer_rows(ident),(0,)*n,Fraction(cap))
    direct = {w for w in ambient if any(w) and evaluate(w,omega,p)==0}
    assert set(source)==direct
    print("independent physical audit",nodes,"nodes; certified minimum",best,
          "uniform minimum-shell source size",len(ground))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--degree",type=int,choices=(8,16),default=8)
    run(parser.parse_args().degree)
