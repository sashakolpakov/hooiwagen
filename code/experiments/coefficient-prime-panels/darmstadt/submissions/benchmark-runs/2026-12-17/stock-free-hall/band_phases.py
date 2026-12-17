"""Read the shortest coefficient rotation within a specified hall band."""
import argparse
import json
from pathlib import Path
from time import process_time

from flint import fmpz_mat

from refine import read
from run import Basis, digest, parse_vector, squared


def candidates(fixture, frame, low, high):
    wire, basis = read(fixture), read(frame)
    original = Basis.read(wire)
    if not 1 <= low <= high <= original.cutoff:
        raise ValueError('Band must be inside the original organizer cutoff')
    rows = [list(map(int, line.split())) for line in basis.splitlines()]
    d, n = len(rows), original.rank
    if not 1 <= d <= n or any(len(row) != d for row in rows):
        raise ValueError('Expected a square frame on the first d coordinates')
    if abs(fmpz_mat(rows).det()) != original.column[0]:
        raise ValueError('Wrong original-support determinant')
    physical = [row + [0]*(n-d) for row in rows]
    for row in physical:
        original.verify(row)
    polynomial = parse_vector(wire.strip().splitlines()[-1].decode('ascii'))[:-1]
    start = process_time()
    best = None
    for i, row in enumerate(physical):
        current = row
        for rotation in range(original.index):
            q = squared(current)
            if low <= q <= high and (best is None or q < best['q']):
                _, t0 = original.verify(current,q)
                best = dict(q=q, t0=t0, row=i, rotation=rotation, word=current)
            top = current[-1]
            current = [x-top*a for x,a in zip([0,*current[:-1]],polynomial)]
        if current != row:
            raise ValueError('Organizer polynomial did not close the phase orbit')
    return dict(rank=n,index=original.index,seed=original.seed,fixture_sha256=original.sha,
                basis_sha256=digest(basis),band=[low,high],checked_rotations=d*original.index,
                cpu=process_time()-start,best=best)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture',type=Path)
    parser.add_argument('frame',type=Path)
    parser.add_argument('low',type=int)
    parser.add_argument('high',type=int)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(candidates(args.fixture,args.frame,args.low,args.high),indent=2)+'\n')
