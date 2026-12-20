"""Price safe fixed-point lower forms and count their outer prefixes."""
import argparse
from fractions import Fraction
import json
from math import isqrt, prod, sqrt
from pathlib import Path
import sys

from flint import fmpz_mat

from refine import read
from run import Basis, HERE, digest

sys.path.insert(0, str(HERE.parents[3]))
from public_forms import pivots, verify_small_search_range


def fit(gram, cap, scale):
    exact = pivots(gram)
    triangle = [[0]*i + [round(Fraction(scale*x, row[0])) for x in row]
                for i, (_, row) in enumerate(exact)]
    a = fmpz_mat(triangle)
    for divisor in (100000, 10000, 1000, 100, 10):
        weights = [row[0]*(divisor-1)//(last*divisor) for last, row in exact]
        if min(weights) <= 0:
            continue
        weighted = fmpz_mat([[v*w for v in row] for row, w in zip(triangle, weights)])
        try:
            pivots(scale*scale*gram - a.transpose()*weighted)
            verify_small_search_range(cap, scale, weights, triangle)
        except (AssertionError, ValueError):
            continue
        return triangle, weights, divisor
    raise ValueError('No safely representable positive lower form at this scale')


def prefix_counts(triangle, weights, scale, cap, depth):
    n = len(weights)
    counts = [0]*(depth+1)
    coefficients = [0]*n

    def visit(i, remaining, has_sign):
        assigned = n-i-1
        counts[assigned] += 1
        if assigned == depth:
            return
        center_offset = sum(triangle[i][j]*coefficients[j] for j in range(i+1,n))
        radius = isqrt(remaining//weights[i])
        low = -((radius+center_offset)//scale)
        high = (radius-center_offset)//scale
        if not has_sign:
            low = max(0,low)
        for z in range(low,high+1):
            coefficients[i] = z
            used = weights[i]*(scale*z+center_offset)**2
            visit(i-1,remaining-used,has_sign or z != 0)

    visit(n-1,cap*scale*scale,False)
    return counts


def audit(fixture, frame, cap, depth, scales):
    original = Basis.read(read(fixture))
    raw = read(frame)
    rows = [list(map(int, line.split())) for line in raw.splitlines()]
    for row in rows:
        original.verify(row)
    b = fmpz_mat(rows)
    determinant = abs(int(b.det()))
    if determinant != original.column[0] or not 0 < depth <= original.rank:
        raise ValueError('Wrong basis, determinant or prefix depth')
    gram = b*b.transpose()
    records = []
    for s in scales:
        triangle, weights, divisor = fit(gram,cap,s)
        inflation = Fraction(determinant**2,prod(weights))
        records.append(dict(scale=s, shrink_denominator=divisor,
                            squared_volume_ratio=str(inflation),
                            volume_ratio=sqrt(inflation),
                            exact_outer_counts=prefix_counts(triangle,weights,s,cap,depth)))
    return dict(rank=original.rank,index=original.index,seed=original.seed,fixture_sha256=original.sha,
                basis_sha256=digest(raw),cap=cap,depth=depth,records=records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture',type=Path)
    parser.add_argument('frame',type=Path)
    parser.add_argument('--cap',type=int,required=True)
    parser.add_argument('--depth',type=int,default=5)
    parser.add_argument('--scale',type=int,nargs='+',default=(32768,131072,1048576))
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    result = audit(args.fixture,args.frame,args.cap,args.depth,args.scale)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
