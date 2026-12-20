"""Certify the complete shortest shell on an original Darmstadt coefficient lattice.

Requires python-flint and the companion C++17 program. The published HNF and
candidate reduction are checked exactly. Search uses an integer lower Gram
matrix so that enumeration needs no floating-point pruning decisions.
"""
import argparse
import hashlib
import json
import platform
import re
import subprocess
import time
import zipfile
from fractions import Fraction
from pathlib import Path

import flint
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
SITE = 'https://www.latticechallenge.org/ideallattice-challenge/'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def integers(line):
    return [int(x) for x in re.findall(rb'-?\d+', line)]


def actual_input(n, m, seed):
    archive = HERE / f'archive-{n}.zip'
    member = f'ideallatticedim{n}index{m}seed{seed}.txt'
    if archive.exists():
        with zipfile.ZipFile(archive) as z:
            raw = z.read(member)
        source = dict(kind='official downloadable archive',
                      url=SITE + f'download/ideallatticedim{n}.zip',
                      archive_sha256=sha(archive.read_bytes()), member=member)
    else:
        raw = (HERE / f'generator-{m}-{seed}.txt').read_bytes()
        source = dict(kind='official online generator output',
                      url=SITE + 'generator.php',
                      form=dict(dimension=m, seed=seed, sent='true'))
    lines = raw.splitlines()
    assert integers(lines[n+1]) == [n, m, seed] and len(lines) == n+3
    basis = [integers(line) for line in lines[:n]]
    assert all(len(row) == n for row in basis)
    for i in range(n):
        assert all(basis[i][j] == int(i == j) for j in range(1,n))
    index = basis[0][0]
    assert index > 1
    root = -basis[1][0] % index
    powers = [pow(root,j,index) for j in range(n)]
    assert all(sum(a*b for a,b in zip(row,powers)) % index == 0 for row in basis)
    poly = integers(lines[n+2])
    assert sum(a*pow(root,j,index) for j,a in enumerate(poly)) % index == 0
    return index, powers, basis, poly, {**source, 'instance_sha256':sha(raw)}


def positive_pivots(matrix):
    """Unpivoted fraction-free elimination. Pivots are leading Gram determinants."""
    a = [list(map(int, row)) for row in matrix.tolist()]
    n = len(a)
    prev = 1
    data = []
    for i in range(n):
        pivot = a[i][i]
        if pivot <= 0:
            raise ValueError('matrix is not positive definite')
        data.append((prev, a[i][i:]))
        for j in range(i+1,n):
            for k in range(j,n):
                product = a[j][k]*pivot - a[i][j]*a[i][k]
                a[j][k], rem = divmod(product,prev)
                assert rem == 0
        prev = pivot
    return data


def descriptor(gram):
    # q0(z)=sum_i w_i (sum_{j>=i} A_ij z_j)^2 / scale^2.
    # Optimize its closeness; its validity is decided by a full exact SPD test.
    scale = 1 << 15
    n = gram.nrows()
    ldl = positive_pivots(gram)
    A = []
    for i, (_, row) in enumerate(ldl):
        A.append([0]*i+[round(Fraction(scale*a,row[0])) for a in row])
    a = fmpz_mat(A)
    for denominator in (100000,10000,1000,100,10):
        weights = [(row[0]*(denominator-1))//(prev*denominator) for prev,row in ldl]
        assert all(w > 0 for w in weights)
        w = fmpz_mat([[weights[i] if i==j else 0 for j in range(n)] for i in range(n)])
        try:
            positive_pivots(scale**2*gram - a.transpose()*w*a)
        except ValueError:
            continue
        return scale, weights, A, denominator
    raise ValueError('no checked lower Gram')


def run(n,m,seed,limit,timeout):
    start = time.monotonic()
    index, powers, original, poly, source = actual_input(n,m,seed)
    fn = HERE/f'reduced-{n}-{m}.txt'
    rows = [integers(s) for s in fn.read_bytes().splitlines() if integers(s)]
    assert len(rows)==n and all(len(r)==n for r in rows)
    C = fmpz_mat(rows)
    # Inclusion and equal index give equality with the public HNF.
    assert abs(C.det())==index
    assert all(sum(a*b for a,b in zip(r,powers)) % index==0 for r in rows)
    witness = min(rows,key=lambda r:sum(x*x for x in r))
    wf = HERE/f'candidate-{n}-{m}.txt'
    if wf.exists():
        r = integers(wf.read_bytes())
        assert len(r)==n and any(r) and sum(a*b for a,b in zip(r,powers))%index==0
        witness = min((witness,r),key=lambda v:sum(x*x for x in v))
    cap=sum(x*x for x in witness)
    scale, w, a, denominator=descriptor(C*C.transpose())
    lines = [f'{n} {scale} {cap} {limit}',' '.join(map(str,w))]
    lines.extend(' '.join(map(str,a[i][i:])) for i in range(n))
    setup = time.monotonic()-start
    proc=subprocess.run([str(HERE/'enumerate')],input='\n'.join(lines),text=True,
                        capture_output=True,timeout=timeout,check=True)
    nodes, leaves=map(int,proc.stderr.split())
    vs = [list(map(int,s.split())) for s in proc.stdout.splitlines()]
    assert len(vs)==leaves and all(len(v)==n for v in vs)
    shell=[]
    best=cap
    nonzero=0
    for v in vs:
        if not any(v):
            continue
        values = list(map(int,(fmpz_mat([v])*C).tolist()[0]))
        cost = sum(x*x for x in values)
        if cost > cap:
            continue
        nonzero+=1
        # Independent direct representation by original HNF rows.
        assert (values[0]-sum(values[j]*original[j][0] for j in range(1,n))) % index==0
        assert sum(a*b for a,b in zip(values,powers)) % index==0
        if cost<best:
            best=cost
            shell=[]
        if cost==best:
            shell.extend((values, [-x for x in values]))
    assert any(shell)
    shell.sort()
    shellhash=sha(json.dumps(shell,separators=(',',':')).encode())
    ret=dict(dimension=n,conductor=m,seed=seed,provenance=source,polynomial=poly,
             determinant=str(index),determinant_bits=index.bit_length(),root=str(powers[1]),
             reduced_basis_sha256=sha(fn.read_bytes()),certified_minimum_squared=best,
             original_coefficient_word=shell[0],complete_signed_shell_size=len(shell),
             signed_shell_sha256=shellhash,certified_search_cap=cap,positive_gram_slack=f'1/{denominator}',
             enumeration_nodes=nodes,lower_form_sign_representatives_including_zero=leaves,
             true_nonzero_words_through_incumbent=2*nonzero,proof_setup_seconds=round(setup,4),
             setup_search_and_original_checks_seconds=round(time.monotonic()-start,4),
             verifier_sha256=sha(Path(__file__).read_bytes()),enumerator_sha256=sha((HERE/'enumerate.cpp').read_bytes()),
             python=platform.python_version(),python_flint=flint.__version__,platform=platform.platform())
    if poly==[1]+[0]*(n-1)+[1]:
        orbit=set()
        current=shell[0]
        for _ in range(2*n):
            orbit.add(tuple(current))
            current=[-current[-1]]+current[:-1]
        ret['one_signed_rotation_orbit']=orbit==set(map(tuple,shell))
    return ret


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('dimension',type=int)
    args.add_argument('conductor',type=int)
    args.add_argument('--seed',type=int,default=0)
    args.add_argument('--nodes',type=int,default=1600000000)
    args.add_argument('--seconds',type=int,default=120)
    opt=args.parse_args()
    if not __debug__:
        raise RuntimeError('assertions must be enabled')
    print(json.dumps(run(opt.dimension,opt.conductor,opt.seed,opt.nodes,opt.seconds),indent=2))
