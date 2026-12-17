"""Replay Hooiwagen's exact Gram preparation and coefficient-phase search."""
import argparse
import gzip
import hashlib
import json
from math import isqrt
from pathlib import Path
import resource
import subprocess
import sys
import time

from flint import fmpz_mat
import numpy as np

HERE = Path(__file__).resolve().parent
for directory in HERE.parents:
    if (directory/'hall_assessment.py').is_file():
        sys.path.insert(0,str(directory))
        break
else:
    raise RuntimeError('Place this reader under the Hooiwagen submissions directory')
from hall_assessment import svp_limit
from verification import Basis, parse_vector


def squared(word):
    return sum(int(x)**2 for x in word)


def phase(row, polynomial, order):
    """Integer rotation and signed two-rotation search from trial.phase."""
    tail = np.array(polynomial[:-1], dtype=np.int64)
    first = np.array(row, dtype=np.int64)
    current = first
    orbit = []
    limit = isqrt((2**63-1)//(5*len(row)))
    for _ in range(order):
        assert all(abs(int(x)) < limit for x in current)
        orbit.append(current)
        following = [0,*map(int,current[:-1])]
        top = int(current[-1])
        current = np.array([a-top*int(b) for a,b in zip(following,tail)],dtype=np.int64)
    assert np.array_equal(current,first)
    a = np.stack(orbit)
    gram = a@a.T
    diagonal = gram.diagonal()
    index = int(diagonal.argmin())
    best, recipe = a[index], ['rotate',index]
    for sign in (-1,1):
        scores = diagonal[:,None]+diagonal+2*sign*gram
        scores[scores<=0] = 2**63-1
        i,j = map(int,np.unravel_index(scores.argmin(),scores.shape))
        if int(scores[i,j]) < squared(best):
            best,recipe = a[i]+sign*a[j],['two rotations',i,sign,j]
    return best.tolist(),recipe


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def cpu():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time()+children.ru_utime+children.ru_stime


def run(args):
    raw = args.fixture.read_bytes()
    if raw.startswith(b'\x1f\x8b'):
        raw = gzip.decompress(raw)
    started, wall = cpu(),time.monotonic()
    original = Basis.read(raw)
    polynomial = parse_vector(raw.strip().splitlines()[-1].decode('ascii'))
    n = original.rank
    dimension = args.prefix or n
    if not 2 <= dimension <= n:
        raise ValueError('Invalid HNF prefix rank')
    params = [dimension,*args.delta]
    if args.centered:
        if dimension != n or original.index not in (n+1,2*(n+1)):
            raise ValueError('The centered arm requires a complete prime-conductor frame')
        params.append(int(original.index % 2 == 0))
    params = ' '.join(map(str,[*params,*original.column[:dimension]]))+'\n'
    process = subprocess.run([str(args.reducer.resolve())],input=params.encode(),
                             capture_output=True,timeout=args.timeout,check=True)
    rows = [list(map(int,line.split())) for line in process.stdout.splitlines()]
    if len(rows) != dimension or any(len(row) != dimension for row in rows):
        raise ValueError('Reducer returned an invalid basis shape')
    if abs(int(fmpz_mat(rows).det())) != original.column[0]:
        raise ValueError('Reducer did not preserve the determinant')
    rows = [row+[0]*(n-dimension) for row in rows]
    scores = [original.verify(row)[0] for row in rows]
    prep_cpu = cpu()-started
    short = svp_limit(n,original.column[0])
    answers = {}
    for i,row in enumerate(rows):
        word,recipe = phase(row,polynomial,original.index)
        q,t0 = original.verify(word)
        hall = 'SVP' if q <= short else 'Approx-SVP' if q <= original.cutoff else 'outside'
        if hall not in answers or q < answers[hall]['q']:
            answers[hall] = dict(q=q,word=word,t0=t0,row=i,donor_q=scores[i],recipe=recipe)
    args.output.with_suffix('.basis').write_bytes(process.stdout)
    result = dict(index=original.index,seed=original.seed,rank=n,hnf_sha=original.sha,delta=args.delta,
                  approx_q_max=original.cutoff,svp_q_max=short,basis_absdet=original.column[0],
                  basis_sha=digest(process.stdout),basis_min_q=min(scores),basis_cpu=prep_cpu,
                  basis_stats=process.stderr.decode().strip(),full_cpu=cpu()-started,
                  full_wall=time.monotonic()-wall,best=answers,
                  native_code_sha=digest((HERE/args.source).read_bytes()),
                  native_binary_sha=digest(args.reducer.read_bytes()),replay_source_sha=digest(Path(__file__).read_bytes()))
    args.output.write_text(json.dumps(result,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture',type=Path)
    parser.add_argument('--reducer',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--delta',type=int,nargs=2,default=(99,100))
    parser.add_argument('--timeout',type=float,default=420)
    parser.add_argument('--centered',action='store_true')
    parser.add_argument('--prefix',type=int)
    parser.add_argument('--source',choices=['gram_hnf.cpp','gram_lazy.cpp','gram_centered.cpp'])
    args=parser.parse_args()
    if args.source is None:
        args.source = 'gram_centered.cpp' if args.centered else 'gram_hnf.cpp'
    run(args)


if __name__ == '__main__':
    main()
