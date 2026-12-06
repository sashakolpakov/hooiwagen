"""Check original-metric cuts from an unsuccessful conditional response."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

from flint import fmpq_mat, fmpz_mat
from exact_svp import ldl
from folded_anchor_windows import energy, evaluate, native_basis
from native_full_lane_join import lll_basis, matmul, transpose


def matrix(a):
    return [[F(str(z)) for z in row] for row in a.tolist()]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def apply(a, x):
    return tuple(dot(row, x) for row in a)


def ball(metric, center, cap):
    """All integer points in one rational ellipsoid and the number of nodes."""
    lower, diag = ldl(metric)
    n = len(center)
    z = [0]*n
    found = []
    nodes = 0

    def visit(i, spent):
        nonlocal nodes
        nodes += 1
        if i < 0:
            found.append(tuple(z))
            return
        mid = center[i] - sum(lower[j][i]*(z[j]-center[j]) for j in range(i+1, n))
        mid = F(mid)
        num, den = mid.numerator, mid.denominator
        r2 = (cap-spent)*den*den/diag[i]
        radius = isqrt(r2.numerator//r2.denominator)
        for value in range(-((radius-num)//den), (radius+num)//den+1):
            z[i] = value
            visit(i-1, spent+diag[i]*(value-mid)**2)

    visit(n-1, F(0))
    return found, nodes


def comparison_image(cuts, inverse_metric, center, budget):
    """Return all attainable image keys in the projected real ellipsoid."""
    height = len(cuts)
    normals = fmpz_mat([[int(v) for v in row] for row, _ in cuts])
    if normals.rank() < height:
        return None
    # Columns of image_basis generate the exact joint integral image.
    hnf = normals.transpose().hnf().tolist()
    image_basis = fmpq_mat([row for row in hnf if any(row)]).transpose()
    a = fmpq_mat(normals)
    quotient_metric = (a * inverse_metric * a.transpose()).inv()
    coefficient_metric = image_basis.transpose() * quotient_metric * image_basis
    real_image = apply(matrix(a), center)
    coefficients = apply(matrix(image_basis.inv()), real_image)
    points, nodes = ball(matrix(coefficient_metric), coefficients, budget)
    image = matrix(image_basis)
    keys = [apply(image, point) for point in points]
    survivors = [key for key in keys if all(v >= rhs for v, (_, rhs) in zip(key, cuts))]
    return survivors, len(points), nodes


def strictly_inside_ball(radius_sq, distance_sq, outer_sq):
    """Test sqrt(radius_sq) + sqrt(distance_sq) < sqrt(outer_sq) exactly."""
    slack = outer_sq - radius_sq - distance_sq
    return slack > 0 and slack**2 > 4*radius_sq*distance_sq


def run(n, p, omega, cut, order='pure'):
    if not (n > 1 and n & (n-1) == 0 and 0 < cut < n and pow(omega, n, p) == p-1):
        raise ValueError('Expected a dyadic primitive root and a proper split.')
    seed = native_basis(n, p, omega)
    basis = matmul(transpose(lll_basis(matmul(seed, transpose(seed)))), seed)
    incumbent = min(energy(row) for row in basis)
    frame_work = Counter()
    if order == 'pure':
        # A finite acquisition rule for the small fixture. Its cost is charged.
        def pure_min(indices):
            side = [basis[i] for i in indices]
            gram = matmul(side, transpose(side))
            points, nodes = ball(gram, (0,)*len(side), F(incumbent))
            frame_work['pure selection nodes'] += nodes
            return min((dot(z, apply(gram,z)) for z in points if any(z)), default=incumbent+1)
        best = None
        for first in combinations(range(n), cut):
            if cut*2 == n and 0 not in first:
                continue
            other = tuple(i for i in range(n) if i not in first)
            u, v = pure_min(first), pure_min(other)
            frame_work['splits tested'] += 1
            score = (min(u,v), u+v, first)
            if best is None or score > best[0]:
                best = score, first+other
        perm = best[1]
    elif order == 'interleaved':
        perm = (*range(0,n,2), *range(1,n,2))
    else:
        perm = tuple(range(n))
    basis = [basis[i] for i in perm]
    full = fmpq_mat(matmul(basis, transpose(basis))).tolist()
    a = fmpq_mat([r[:cut] for r in full[:cut]])
    d = fmpq_mat([r[cut:] for r in full[cut:]])
    c = fmpq_mat([r[cut:] for r in full[:cut]])
    am, dm, ct = matrix(a), matrix(d), matrix(c.transpose())
    schur_x = matrix(a-c*d.inv()*c.transpose())
    schur_y_mat = d-c.transpose()*a.inv()*c
    mi, di = matrix(schur_y_mat.inv()), matrix(d.inv())
    nx, ny = cut, n-cut
    zero = (0,)*ny
    report = {}
    for bound in (incumbent-1, incumbent-2):
        if bound < 1:
            continue
        stats = Counter()
        domain, stats['body projection nodes'] = ball(schur_x, (0,)*nx, F(bound))
        rows = {}
        for x in domain:
            rows[x] = (int(dot(x, apply(am, x))), tuple(2*z for z in apply(ct, x)))

        def response(price):
            return min(domain, key=lambda x: (rows[x][0]+dot(rows[x][1], price), x))

        memo = {}

        def complete(x):
            if x in memo:
                return memo[x]
            const, slope = rows[x]
            center = tuple(-v/2 for v in apply(di, slope))
            trial = tuple(round(t) for t in center)
            if not any(trial):
                units = [tuple(s*int(i == j) for j in range(ny))
                         for i in range(ny) for s in (-1, 1)]
                trial = min(units, key=lambda u: dot(u, apply(dm, u))+dot(slope, u))
            err = tuple(a-b for a,b in zip(trial,center))
            opts, nodes = ball(dm, center, dot(err, apply(dm, err)))
            stats['completed affine fibers'] += 1
            stats['affine nodes'] += nodes
            result = min((int(const+dot(slope, y)+dot(y, apply(dm, y))), y)
                         for y in opts if any(y))
            memo[x] = result
            return result

        def physical(x, y):
            return tuple(dot(x+y, col) for col in zip(*basis))

        best_pure = min((rows[x][0] for x in domain if any(x)), default=None)
        anchor = response(zero)
        first, _ = complete(anchor)
        stats['initial energy'] = first
        gap = first-bound
        hits = [first] if first <= bound else []
        cuts = [(zero, 0)] if first <= bound else []
        # A one-level Bellman residual for each genuine body record.
        for x in (domain if first > bound else []):
            offset = rows[anchor][0]-rows[x][0]
            normal = tuple(a-b for a,b in zip(rows[anchor][1], rows[x][1]))
            metric_normal = apply(mi, normal)
            norm_sq = dot(normal, metric_normal)
            if not norm_sq or (gap-offset)**2 > bound*norm_sq:
                stats['cuts outside ellipsoid'] += 1
                continue
            cuts.append((normal, gap-offset))
            trial_price = tuple(v*(gap-offset)/norm_sq for v in metric_normal)
            candidate = response(trial_price)
            value, y = complete(candidate)
            if value <= bound:
                word = physical(candidate, y)
                assert energy(word) == value and evaluate(word, omega, p) == 0
                hits.append(value)
        stats['initial branches'] = len(cuts)
        stats['successful initial branches'] = len(hits)
        stats['body records'] = len(domain)
        # Complete the negative decision using inequalities valid on every
        # exterior. The independently enumerated opposite list is read later.
        certified_empty = False
        if not hits and (best_pure is None or best_pure > bound):
            for x in domain:
                if x in memo:
                    continue
                const, slope = rows[x]
                center = tuple(-v/2 for v in apply(di, slope))
                radius_sq = F(bound-const) + dot(center, apply(dm, center))
                comparisons = []
                cut_found = False
                for z, (lower, _) in memo.items():
                    az, bz = rows[z]
                    cz = tuple(-v/2 for v in apply(di,bz))
                    rz_sq = lower-az+dot(cz,apply(dm,cz))
                    shift = tuple(round(s-t) for s,t in zip(center,cz))
                    difference = tuple(t+v-s for s,t,v in zip(center,cz,shift))
                    distance_sq = dot(difference,apply(dm,difference))
                    stats['translated empty balls tested'] += 1
                    if strictly_inside_ball(radius_sq, distance_sq, rz_sq):
                        # Completing z omitted zero, hence its translated
                        # open ball can contain only this named lattice point.
                        if any(shift):
                            value = const+dot(slope,shift)+dot(shift,apply(dm,shift))
                            if value <= bound:
                                assert evaluate(physical(x,shift), omega, p) == 0
                                hits.append(int(value))
                        stats['bodies settled by translated empty ball'] += 1
                        cut_found = True
                        break
                    normal = tuple(i-j for i,j in zip(bz,slope))
                    threshold = lower-bound+const-rows[z][0]
                    comparisons.append((normal, threshold))
                if hits:
                    break
                if cut_found:
                    continue
                for size in (1, 2):
                    for selected in combinations(comparisons, size):
                        result = comparison_image(selected, d.inv(), center, radius_sq)
                        stats['comparison sets tested'] += 1
                        if result is None:
                            continue
                        keys, points, nodes = result
                        stats['projected image nodes'] += nodes
                        stats['projected image points'] += points
                        if not keys:
                            stats[f'unpriced bodies excluded by {size} rows'] += 1
                            cut_found = True
                            break
                    if cut_found:
                        break
                if not cut_found:
                    stats['additional complete solves'] += 1
                    value, y = complete(x)
                    if value <= bound:
                        assert evaluate(physical(x,y), omega, p) == 0
                        hits.append(value)
                        break
            certified_empty = not hits
        # Independent opposite-side list audit on this small instance.
        opp, stats['opposite projection audit nodes'] = ball(matrix(schur_y_mat), zero, F(bound))
        eligible = [y for y in opp if any(y)]
        surviving = [y for y in eligible if any(dot(row, y) >= t for row,t in cuts)]
        winners = []
        for y in eligible:
            x = response(y)
            value = rows[x][0]+dot(rows[x][1], y)+dot(y, apply(dm, y))
            if value <= bound:
                assert y in surviving
                winners.append(int(value))
        if certified_empty:
            assert not winners and (best_pure is None or best_pure > bound)
        stats['opposite records through relaxation'] = len(eligible)
        stats['opposite records after disjunction'] = len(surviving)
        stats['affordable opposite records'] = len(winners)
        report[bound] = dict(stats=stats, pure=best_pure, returned=min(hits, default=None),
                             certified_empty=certified_empty,
                             audited_mixed=min(winners, default=None))
    return incumbent, perm[:cut], frame_work, report


if __name__ == '__main__':
    opts = ArgumentParser(description=__doc__)
    opts.add_argument('--dimension', type=int, default=8)
    opts.add_argument('--prime', type=int, default=3217)
    opts.add_argument('--root', type=int, default=279)
    opts.add_argument('--body-size', type=int, default=4)
    opts.add_argument('--order', choices=('pure', 'interleaved', 'contiguous'), default='pure')
    args = opts.parse_args()
    print(run(args.dimension,args.prime,args.root,args.body_size, args.order))
