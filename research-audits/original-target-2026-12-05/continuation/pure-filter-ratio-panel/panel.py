"""Seeded exact certificates of planted arithmetic. No quantum or SVP routine."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

from flint import fmpq, fmpq_poly, fmpz, fmpz_poly

HERE = Path(__file__).resolve().parent
TAG = 'pure-filter-ratio-panel-v1-2026-12-06'
DEGREES = (8, 16, 32, 64, 128)
LAWS = ('sign', 'ternary')


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def corpus():
    rows = []
    for n in DEGREES:
        for law in LAWS:
            alphabet = (-1, 1) if law == 'sign' else (-1, 0, 1)
            for seed in range(8):
                case = f'{n}:{law}:{seed}'
                vals = []
                page = 0
                while len(vals) < n:
                    block = hashlib.sha256(f'{TAG}:{case}:{page}'.encode()).digest()
                    vals.extend(alphabet[v % len(alphabet)] for v in block
                                if v < 256 - 256 % len(alphabet))
                    page += 1
                rows.append({'id': case, 'n': n, 'law': law, 'seed': seed, 'f': vals[:n]})
    return rows


def tau(a, n):
    return fmpq_poly([a[j] if j % 2 == 0 else -a[j] for j in range(n)])


def inverse(a, modulus):
    g, v, _ = a.xgcd(modulus)
    assert g == 1 and a*v % modulus == 1
    return v % modulus


def reduced_gate(num, den, k):
    d = k + 1
    return num**(2*k*d) * fmpz(d)**d < den**(2*k*d) << (2*k*k+k*d)


def chebyshev(ns, nh, n, k):
    # Enclose R=(ns/nh)^(1/n) by dyadic rationals. Since the gate increases
    # with R, one strict integer comparison suffices at either endpoint.
    for bits in (12, 24, 48, 96):
        den = fmpz(1) << bits
        lo = ((ns << (n*bits)) // nh).root(n)
        if reduced_gate(lo+1, den, k):
            return True, bits
        if not reduced_gate(lo, den, k):
            return False, bits
    d = k + 1
    return (ns**(2*k*d) * fmpz(d)**(d*n)
            < nh**(2*k*d) << (n*(2*k*k+k*d))), 0


def assess(row):
    n = row['n']
    vals = row['f']
    if not any(vals):
        return {'status': 'singular'}
    p = fmpz_poly([1] + [0]*(n-1) + [1])
    modulus = fmpq_poly(p)
    h = fmpq_poly(vals) * fmpq_poly([vals[0]]+[-v for v in vals[:0:-1]]) % modulus
    other = tau(h, n)
    z = h+other
    hinv = inverse(h, modulus)
    y = h*tau(hinv, n) % modulus
    iy = other*hinv % modulus
    assert other*y % modulus == h and iy*y % modulus == 1
    assert h.denom() == z.denom() == 1
    nh = p.resultant(h.numer())
    nz = p.resultant(z.numer())
    assert 0 < nh and 0 < nz and p.resultant(other.numer()) == nh
    D = y.denom()
    local = D % 2 == 1 and all((v % 2) == (j == 0)
                                for j, v in enumerate([y.numer()[i] for i in range(n)]))
    # r is the least positive integer in A. It is computable as the content
    # denominator of A^-1: columns of an inverse principal-ideal basis are
    # signed rotations of iy. Test r/y integral and (y-r)/(2y) integral.
    r = iy.denom()
    lift_in_A = (r*iy).denom() == 1
    coset = lift_in_A and (1-r*iy).denom() == 1 and ((1-r*iy)/2).denom() == 1
    rational_gate = (4**n)*nz < (11**n)*nh
    ch128, prec128 = chebyshev(nz, nh, n, 128)
    ch127, prec127 = chebyshev(nz, nh, n, 127)
    assert not rational_gate or (ch128 and ch127)
    mean = z[0]
    trace = (2*mean)**n < 3**n*nz
    chi = h[0]*hinv[0]
    terminal = chi <= 3*((2*n).bit_length()-1)
    # A specified rational center within relative 1/n of the ideal center.
    den = 2**32
    gz_lo = fmpq((nz << (32*n)).root(n), den)
    center = fmpq(4, 3)*gz_lo
    distance = (z*z % modulus)[0]-2*center*mean+center**2
    assert distance >= 0
    bdd = (441*distance/400)**(n//2) <= nz
    return dict(status='complete', nh=str(nh), nz=str(nz), mean_z=str(mean), chi=str(chi),
                D=str(D), r=str(r), local=bool(local), lift_in_A=bool(lift_in_A),
                coset=bool(coset), conservative=bool(rational_gate), cheb128=bool(ch128),
                cheb127=bool(ch127), dyadic_bits_k128=prec128, dyadic_bits_k127=prec127,
                trace=bool(trace), terminal=bool(terminal), center=str(center),
                distance_sq=str(distance), bdd=bool(bdd))


def read_frozen():
    manifest = json.loads((HERE/'protocol.json').read_text())
    assert digest(Path(__file__).read_bytes()) == manifest['source_sha256']
    assert digest((HERE/'inputs.json').read_bytes()) == manifest['inputs_sha256']
    rows = json.loads((HERE/'inputs.json').read_text())
    assert rows == corpus()
    return manifest, rows


def one(row):
    moment = time.perf_counter()
    try:
        job = subprocess.run([sys.executable, __file__, 'child', row['id']], timeout=15,
                             capture_output=True, text=True)
        rec = (json.loads(job.stdout) if job.returncode == 0
               else {'status': 'error', 'stderr': job.stderr, 'exit': job.returncode})
    except subprocess.TimeoutExpired:
        rec = {'status': 'timeout'}
    return {'id': row['id'], 'seconds': round(time.perf_counter()-moment, 5), **rec}


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'write-inputs':
        (HERE/'inputs.json').write_text(json.dumps(corpus(), separators=(',', ':'))+'\n')
    elif mode == 'child':
        _, rows = read_frozen()
        print(json.dumps(assess(next(row for row in rows if row['id'] == sys.argv[2]))))
    elif mode == 'run':
        _, rows = read_frozen()
        assert all(reduced_gate(fmpz(11),fmpz(4),k) for k in (127,128))
        start = time.perf_counter()
        with ThreadPoolExecutor(max_workers=4) as pool:
            result = list(pool.map(one, rows))
        (HERE/'result.json').write_text(json.dumps(dict(protocol_sha256=digest((HERE/'protocol.json').read_bytes()),
             elapsed_seconds=round(time.perf_counter()-start,5), rows=result),indent=2)+'\n')
        print('all rows',len(result),'elapsed',round(time.perf_counter()-start,3))
