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
from phase_forms import negacyclic_phase, omitted_coordinate_phase
from prime_power_phase import block_phase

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
    degree = len(row)
    coefficients = list(polynomial)
    if order == 2*degree and coefficients == [1, *([0]*(degree-1)), 1]:
        return negacyclic_phase(row)
    if order == degree+1 and coefficients == [1]*(degree+1):
        return omitted_coordinate_phase(row)
    if order == 2*(degree+1) and coefficients == [(-1)**j for j in range(degree+1)]:
        return omitted_coordinate_phase(row, twice=True)
    for twice, base_order in ((False, order), (True, order//2)):
        if twice and order % 2:
            continue
        stride = base_order - degree
        if not 1 < stride <= degree or degree % stride:
            continue
        expected = [((-1)**j if twice else 1) if j % stride == 0 else 0
                    for j in range(degree+1)]
        if coefficients == expected:
            return block_phase(row, stride, twice)
    return phase_general(row, polynomial, order)


def phase_general(row, polynomial, order):
    """Retain every single rotation and bound pairs when the orbit is wide."""
    tail = polynomial[:-1]
    first = list(map(int, row))
    current = first
    orbit = []
    limit = isqrt((2**63-1)//(5*len(row)))
    widest = 0
    for _ in range(order):
        orbit.append(current)
        widest = max(widest, max(map(abs, current)))
        top = current[-1]
        current = [a-top*b for a,b in zip([0,*current[:-1]],tail)]
    if current != first:
        raise ValueError('Organizer polynomial did not close the rotation')
    if widest >= limit:
        scores = [squared(v) for v in orbit]
        shortest = sorted(range(order),key=scores.__getitem__)[:32]
        index = shortest[0]
        best, grade, recipe = orbit[index], scores[index], ['rotate',index]
        for i in sorted(shortest):
            for j in sorted(shortest):
                for sign in (-1,1):
                    word = [x+sign*y for x,y in zip(orbit[i],orbit[j])]
                    score = squared(word)
                    if 0 < score < grade:
                        best, grade, recipe = word, score, ['two rotations',i,sign,j]
        return best,recipe
    a = np.asarray(orbit,dtype=np.int64)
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


def run_worker(worker, payload, seconds):
    try:
        return subprocess.run([str(worker.resolve())], input=payload, capture_output=True,
                              check=True, timeout=seconds)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        diagnostic = (error.stderr or b'').decode(errors='replace').strip()
        status = (f'exit {error.returncode}' if isinstance(error, subprocess.CalledProcessError)
                  else f'{seconds:g}-second wall guard')
        if diagnostic:
            status += '\n' + diagnostic
        raise RuntimeError(f'{worker.name} stopped at {status}') from None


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
    process = run_worker(args.reducer, params.encode(), args.timeout)
    rows = [list(map(int,line.split())) for line in process.stdout.splitlines()]
    if len(rows) != dimension or any(len(row) != dimension for row in rows):
        raise ValueError('Reducer returned an invalid basis shape')
    if abs(int(fmpz_mat(rows).det())) != original.column[0]:
        raise ValueError('Reducer did not preserve the determinant')
    rows = [row+[0]*(n-dimension) for row in rows]
    checked = [original.verify(row) for row in rows]
    prep_cpu = cpu()-started
    short = svp_limit(n,original.column[0])
    answers = {}
    for i,row in enumerate(rows):
        if args.prepare_only:
            word,recipe = row,['rotate',0]
            q,t0 = checked[i]
        else:
            word,recipe = phase(row,polynomial,original.index)
            q,t0 = original.verify(word)
        hall = 'SVP' if q <= short else 'Approx-SVP' if q <= original.cutoff else 'outside'
        if hall not in answers or q < answers[hall]['q']:
            answers[hall] = dict(q=q,word=word,t0=t0,row=i,donor_q=checked[i][0],recipe=recipe)
    args.output.with_suffix('.basis').write_bytes(process.stdout)
    result = dict(index=original.index,seed=original.seed,rank=n,hnf_sha=original.sha,delta=args.delta,
                  approx_q_max=original.cutoff,svp_q_max=short,basis_absdet=original.column[0],
                  basis_sha=digest(process.stdout),basis_min_q=min(q for q,_ in checked),basis_cpu=prep_cpu,
                  basis_stats=process.stderr.decode().strip(),full_cpu=cpu()-started,
                  full_wall=time.monotonic()-wall,best=answers,phase_scanned=not args.prepare_only,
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
    parser.add_argument('--prepare-only',action='store_true',
                        help='save the checked frame and raw-row grades without reading phases')
    parser.add_argument('--source',choices=['gram_hnf.cpp','gram_lazy.cpp','gram_centered.cpp'])
    args=parser.parse_args()
    if args.source is None:
        args.source = 'gram_centered.cpp' if args.centered else 'gram_hnf.cpp'
    run(args)


if __name__ == '__main__':
    main()
