"""Enumerate a certified single orbit ellipsoid using the native fplll closed-ball adapter."""
import argparse
import hashlib
import json
from math import isqrt, lgamma, log, pi
from pathlib import Path
import re
import runpy
import shutil
import subprocess
from time import perf_counter

import numpy as np
from flint import fmpz_mat

MIXTURES = ((1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (3, 1))


def rotated(word):
    return (-word[-1], *word[:-1])


def suffix_score(rows, squared_radius):
    """Log of the sum of suffix-ball volume estimates. This selects a basis only."""
    _, r = np.linalg.qr(np.array(rows, dtype=float).T, mode='reduced')
    log_diag = np.log(np.abs(r.diagonal()))
    scores = [j/2*log(pi*max(1, squared_radius)) - lgamma(j/2+1) - log_diag[-j:].sum()
              for j in range(1, len(rows)+1)]
    result = float(np.logaddexp.reduce(scores))
    assert np.isfinite(result)
    return result


def encode(rows):
    return ('['+'\n'.join('['+' '.join(map(str,row))+']' for row in rows)+']\n').encode()


def reduce_embedding(rows, radius, bkz, strategy):
    """Compare the original against four BKZ-40 tours on the chosen ellipsoid."""
    started = perf_counter()
    n = len(rows)
    exe = shutil.which(bkz)
    if not exe:
        raise RuntimeError(f'fplll executable unavailable: {bkz}')
    binary = Path(exe).resolve()
    strategy = strategy or (binary.parents[1]/'share/fplll/strategies/default.json')
    assert strategy.is_file()
    command = [str(binary),'-a','bkz','-b',str(min(40,n)),'-bkzmaxloops','4',
               '-s',str(strategy),'-of','b']
    done = subprocess.run(command,input=encode(rows),capture_output=True)
    # fplll 5.5.0 returns RED_BKZ_LOOPS_LIMIT=8 for the requested four-tour cap.
    if done.returncode not in (0,8):
        raise RuntimeError(f'BKZ failed with exit {done.returncode}: {done.stderr.decode()}')
    reduced = [list(map(int,re.findall(rb'-?\d+',line))) for line in done.stdout.splitlines()
               if re.search(rb'\d',line)]
    assert len(reduced)==n and all(len(row)==len(rows[0]) for row in reduced)
    physical = fmpz_mat([row[:n] for row in rows]); new_physical = fmpz_mat([row[:n] for row in reduced])
    transform = new_physical*physical.inv()
    assert all(x.denominator==1 for x in transform.entries())
    u = fmpz_mat([[int(x) for x in row] for row in transform.tolist()])
    assert abs(u.det())==1 and u*fmpz_mat(rows)==fmpz_mat(reduced)
    before = suffix_score(rows,radius); after = suffix_score(reduced,radius)
    use_reduced = after < before
    return (reduced if use_reduced else rows), dict(command=command,returncode=done.returncode,
            original_log_volume_sum=before,reduced_log_volume_sum=after,selected='bkz40' if use_reduced else 'original',
            transform_sha256=hashlib.sha256(encode(u.tolist())).hexdigest(),
            strategies_sha256=hashlib.sha256(strategy.read_bytes()).hexdigest(),seconds=perf_counter()-started)


def select_embedding(basis, triangular, weights, scale, cap):
    """Use suffix-volume estimates only to select one valid integral embedding."""
    n = len(basis)
    terms = [(j, isqrt(w)) for j, w in enumerate(weights) if w > 0]
    options = []
    for a, b in MIXTURES:
        rows = [[a*scale*c for c in row] + [b*t*triangular[j][i] for j, t in terms]
                for i, row in enumerate(basis)]
        # The first block recovers physical words after enumeration.  The second
        # uses integer weights rounded down, so its quadratic cost is <= b^2 E.
        radius = (a*a + b*b)*scale**2*cap
        options.append((suffix_score(rows,radius), a, b, radius, rows))
    score, a, b, radius, winner = min(options, key=lambda item: item[:3])
    menu = [dict(a=i, b=j, log_volume_sum=z) for z, i, j, _, _ in options]
    return a, b, radius, winner, menu


def run(args):
    started = perf_counter()
    cert = json.loads(args.certificate.read_text())
    raw = args.instance.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == cert['input_sha256']
    basis = cert['basis']; n = len(basis)
    assert n == 64 and all(len(row)==n for row in basis) and args.cap >= 0
    hnf = [list(map(int, re.findall(rb'-?\d+', line))) for line in raw.splitlines()[:n]]
    assert len(hnf)==n and all(row[1:]==[int(i==j) for j in range(1,n)] for i,row in enumerate(hnf))
    modulus = hnf[0][0]; alpha = -hnf[1][0] % modulus
    powers = [pow(alpha,j,modulus) for j in range(n)]
    def belongs(w):
        return len(w)==n and (w[0]-sum(w[j]*hnf[j][0] for j in range(1,n)))%modulus==0 and sum(x*y for x,y in zip(w,powers))%modulus==0
    c = fmpz_mat(basis); gram = c*c.transpose()
    assert modulus>1 and abs(c.det()) == modulus and pow(alpha,n,modulus)==modulus-1
    assert all(map(belongs,basis)) and belongs(cert['public_word'])
    forms = runpy.run_path(str(args.forms or args.certificate.with_name('public_forms.py')))
    scale, lower, tri = forms['lower_form'](gram)
    fit_cap = sum(x*x for x in cert['public_word'])
    assert (scale, lower, tri)==(cert['scale'],cert['lower_weights'],cert['triangular'])
    fit_started = perf_counter()
    if args.saved_weights:
        weights, width = cert['orbit_weights'], None
        weight_source = 'saved certificate'
    else:
        weights, width = forms['orbit_weights'](c,fit_cap,lower)
        weight_source = 'recomputed from the supplied basis and public word'
    fit_seconds = perf_counter() - fit_started
    assert len(weights)==n and all(type(w) is int and w>=0 for w in weights)
    # Different optimizer/BLAS versions may return different integers. The
    # exact full-orbit positive-definiteness check below is the validity test.
    weight_hash = hashlib.sha256(json.dumps(weights,separators=(',',':')).encode()).hexdigest()
    # For row coordinates z, signed rotation is z -> z*T.  Verify the
    # complete orbit average exactly before using it to relax membership.
    t = fmpz_mat([rotated(row) for row in basis])*c.inv()
    assert all(x.denominator==1 for x in t.entries())
    t = fmpz_mat([[int(x) for x in row] for row in t.tolist()])
    orbit_sum = fmpz_mat(tri).transpose()*fmpz_mat([[v*w for v in row] for row,w in zip(tri,weights)])
    for _ in range(6):
        orbit_sum += t*orbit_sum*t.transpose(); t=t*t
    assert t == fmpz_mat([[-int(i==j) for j in range(n)] for i in range(n)])
    forms['pivots'](n*scale**2*gram-orbit_sum)
    a,b,radius,rows,menu=select_embedding(basis,tri,weights,scale,args.cap)
    rows, reduction = reduce_embedding(rows,radius,args.bkz,args.strategies)
    payload = encode(rows)
    prep=perf_counter()-started
    setup=dict(mixture=[a,b],mixture_menu=menu,lifted_bkz=reduction,original_cap=args.cap,ellipsoid_cap=radius,
               prepared_input_sha256=hashlib.sha256(payload).hexdigest(),fit_cap=fit_cap,
               fitted_width=width,weight_source=weight_source,weight_sha256=weight_hash,
               saved_weights_match=(weights==cert['orbit_weights']),fit_seconds=fit_seconds,
               setup_seconds=prep)
    print(json.dumps({'step':'prepared','data':setup}),flush=True)
    if args.prepare_only: return
    command = [str(args.ball.resolve()),str(radius),'--project',str(a*scale),str(n),str(args.cap)]
    bounded = subprocess.run(command,input=payload,stdout=subprocess.PIPE,check=True)
    result = json.loads(bounded.stdout); representatives = result.pop('vectors')
    shell = set()
    assert result['signed_count']==len(representatives)==2*result['half_count']
    for v in representatives:
        v=tuple(v); assert 0 < sum(x*x for x in v) <= args.cap
        for _ in range(2*n):
            assert belongs(v); shell.add(v); v=rotated(v)
    footprint=hashlib.sha256(json.dumps(sorted(shell),separators=(',',':')).encode()).hexdigest()
    if args.cap == fit_cap: assert footprint==cert['shell_sha256']
    histogram = {}
    for v in shell:
        g=sum(x*x for x in v); histogram[g]=histogram.get(g,0)+1
    print(json.dumps(dict(step='completed',data={**setup,**result,'signed_original_words':len(shell),
          'original_word_sha256':footprint,'grades':histogram,'total_seconds':perf_counter()-started})),flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable Python assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cap',type=int)
    parser.add_argument('--instance',type=Path,required=True)
    parser.add_argument('--certificate',type=Path,required=True)
    parser.add_argument('--forms',type=Path)
    parser.add_argument('--saved-weights',action='store_true',help='Use the stored integer weights and verify their full orbit average; the default refits from the basis')
    parser.add_argument('--bkz',default='fplll')
    parser.add_argument('--strategies',type=Path)
    parser.add_argument('--ball',type=Path,required=True)
    parser.add_argument('--prepare-only',action='store_true')
    run(parser.parse_args())
