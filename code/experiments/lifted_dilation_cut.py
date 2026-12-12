"""Replay global reciprocal dilation cuts learned from centered projective moments.

Run with Python 3 and python-flint.
The selector searches from the native triple. Integer histograms are built only
after the independent modular transfer has produced a verified candidate.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd, isqrt, lcm
from random import Random

from flint import fmpq_mat, fmpz_mod_ctx, fmpz_mod_mat
from lifted_moment_selection import LiftMoments, candidate, carry_range, reference

MODULUS = (1 << 521) - 1
FIELD = fmpz_mod_ctx(MODULUS)


def dilations(ratios):
    if not ratios:
        return ()
    roots = []
    for value in ratios:
        numerator, denominator = int(value.p), int(value.q)
        if numerator <= 0:
            return ()
        a, b = isqrt(numerator), isqrt(denominator)
        if a*a != numerator or b*b != denominator:
            return ()
        roots.append((a,b))
    common = lcm(*(b for _,b in roots))
    lifts = tuple(sorted({a*(common//b) for a,b in roots}))
    divisor = gcd(*lifts)
    return tuple(w//divisor for w in lifts)


def first_projective_slice(n, p, omega):
    weights = tuple(range(1,n+1))
    side = 1
    while (side+1)**n <= p:
        side += 1
    cap = 2*n
    tr = LiftMoments(n,p,omega,n*side*side,cap,weights)
    stats = Counter()
    for e in range(1,n*side*side+1):
        limit = isqrt(e*tr.suffix[0])
        feasible = []
        for t in range(-limit,limit+1):
            raw = tr.raw(e,t)
            if not raw[0,0]:
                continue
            stats['nonempty_score_slices'] += 1
            for j in carry_range(tr.coeff,weights,e,t,p):
                stats['carry_trials'] += 1
                moments = tr.carry_moments(raw,j)
                physical, rank, _, ratios = candidate(tr,moments,e,t,j,cap)
                scales = dilations(ratios)
                if physical is not None and len(scales)>=2:
                    feasible.append((rank,t,j,ratios,scales))
        if feasible:
            # Use the largest recovered frame on the first feasible energy.
            rank,t,j,ratios,scales = min(feasible,key=lambda x:(-x[0],abs(x[1]),x[1],x[2]))
            stats['moment_DP_transitions'] = tr.transitions
            print(f'Input ({n},{p},{omega}), first energy {e}, chosen score={t}, carry={j}, '
                  f'frame rank={rank}, ratios={tuple(map(str,ratios))}, primitive dilations={scales}')
            print(f'  Projective search work={dict(stats)}')
            return tr,e,t,j,scales
    raise ValueError('The funded projective search did not yield a verified nontrivial scale family')


def evaluate_features(tr, e, t, carry, scale, point):
    """Evaluate the ordinary score slice at both signs without any lift index."""
    q = MODULUS
    choices = range(-isqrt(e),isqrt(e)+1)
    shifts = [{a:(pow(point,scale*h*a,q),pow(point,-scale*h*a,q)) for a in choices}
              for h in tr.coeff]
    transitions = 0

    @lru_cache(None)
    def dp(i, remaining, score, feature):
        nonlocal transitions
        if score*score > remaining*tr.suffix[i]:
            return 0,0,0
        if i==tr.n:
            hit = int(remaining==0 and score==0)
            return hit,hit,hit
        site, bit = divmod(feature-1,tr.bits)
        positive = negative = total = 0
        r = isqrt(remaining)
        for digit in range(-r,r+1):
            subenergy, subscore = remaining-digit*digit,score-tr.weights[i]*digit
            if subscore*subscore>subenergy*tr.suffix[i+1]:
                continue
            if feature and site==i and not ((digit+tr.radius)>>bit)&1:
                continue
            v,w,c = dp(i+1,subenergy,subscore,feature if site>i else 0)
            a,b = shifts[i][digit]
            positive += a*v
            negative += b*w
            total += c
            transitions += 1
        return positive%q,negative%q,total

    left = pow(point,-scale*carry*tr.p,q)
    right = pow(point,scale*carry*tr.p,q)
    rows = [dp(0,e,t,i) for i in range(tr.width)]
    evaluations = [(left*a+right*b-2*c)%q for a,b,c in rows]
    return evaluations, [c for _,_,c in rows], transitions


def modular_rref(rows):
    matrix,rank = fmpz_mod_mat(rows,FIELD).rref()
    return [[int(matrix[i,j]) for j in range(matrix.ncols())] for i in range(rank)]


def projected(rows, width):
    """Project every global polynomial relation onto the sum of feature masks."""
    echelon = modular_rref(rows)
    total_columns = len(rows[0])
    leads = [next(i for i,a in enumerate(row) if a) for row in echelon]
    free = [j for j in range(total_columns) if j not in leads]
    projected_rows = []
    for j in free:
        mask = [0]*width
        mask[j % width] = 1
        for lead, row in zip(leads,echelon):
            mask[lead % width] -= row[j]
        projected_rows.append([a%MODULUS for a in mask])
    return echelon, modular_rref(projected_rows)


def decode_unique(tr, e,t,j,aug,constraints):
    zero = [1]+[0]*(tr.width-1)
    affine = [row+[sum(x*y for x,y in zip(row,aug))%MODULUS] for row in constraints]
    affine.append(zero+[1])
    reduced = modular_rref(affine)
    if len(reduced) != tr.width or any(row[:-1] != [int(i==k) for k in range(tr.width)]
                                       for i,row in enumerate(reduced)):
        return None
    features = [row[-1] for row in reduced]
    return tr.verify(features,e,t,j)


def replay():
    tr,e,t,j,scales = first_projective_slice(4,73,10)
    columns = tr.width*len(scales)
    evaluations = []
    cost = 0
    rng = Random(20261203)
    aug = None
    for _ in range(columns):
        point = rng.randrange(1,MODULUS)
        row = []
        for scale in scales:
            values, counts, work = evaluate_features(tr,e,t,j,scale,point)
            if aug is None:
                aug = counts
            assert counts == aug
            row.extend(values)
            cost += work
        evaluations.append(row)
    eval_space, cuts = projected(evaluations,tr.width)
    _,single_cuts = projected([r[:tr.width] for r in evaluations],tr.width)
    found = decode_unique(tr,e,t,j,aug,cuts)
    assert found is not None, 'Global cuts failed to identify a physically valid word'
    print(f'  Global field replay: {columns} points, {columns} source columns, '
          f'{len(eval_space)} independent defects, {columns-len(eval_space)} global dependencies, '
          f'{len(cuts)} projected cuts, single-scale cuts={len(single_cuts)}, '
          f'{cost} physical digit transitions')
    print(f'  Recovered after anchoring the constant feature: {found}')
    max_distance = isqrt(e*sum(a*a for a in tr.coeff))+abs(tr.p*j)
    bound = 2*max(scales)*max_distance
    print(f'  Uniform-point missed-rank probability <= {columns}*{bound}/(2^521-2)')

    bins = defaultdict(lambda:[0]*columns)
    population = []
    zero = []
    for x in reference(tr.n,e):
        if sum(a*b for a,b in zip(x,tr.weights)) != t:
            continue
        population.append(x)
        d = sum(a*h for a,h in zip(x,tr.coeff)) - tr.p*j
        if d==0:
            zero.append(x)
        else:
            for w,scale in enumerate(scales):
                row = bins[abs(scale*d)]
                for i,val in enumerate(tr.features(x)):
                    row[w*tr.width+i] += val
    assert zero == [found]
    integer_rows = list(bins.values())
    exact_eval,exact_cuts = projected(integer_rows,tr.width)
    assert exact_eval==eval_space and exact_cuts==cuts
    rational_defect_rank = fmpq_mat(integer_rows).rank()
    assert rational_defect_rank == len(eval_space)
    source_projection = [
        [int(col % tr.width == i) for col in range(columns)]
        for i in range(tr.width)
    ]
    rational_cut_rank = fmpq_mat(integer_rows + source_projection).rank() - rational_defect_rank
    assert rational_cut_rank == len(cuts)
    survivors = []
    for x in population:
        features = tr.features(x)
        if all(sum(c*(v-a) for c,v,a in zip(row,features,aug))%MODULUS==0 for row in cuts):
            survivors.append(x)
    assert survivors==[found]
    print(f'  Independent integer-bin audit: population={len(population)}, '
          f'positive dilation bins={len(bins)}, origin count={len(zero)}, '
          f'cut/slice intersection={len(survivors)}, rational projected rank={rational_cut_rank}; '
          f'exact bin and transfer row spaces agree modulo the test prime.')
    print('PASS global projective dilation cuts')


if __name__=='__main__':
    replay()
