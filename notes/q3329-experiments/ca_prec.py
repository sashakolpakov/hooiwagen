"""Precision experiments for the k=256/512 Construction-A planted instance.

The double-GSO LLL dies with 'infinite loop in babai'. Try, in order:
1. fpllll GSO with float_type='long double'
2. fplll CLI with mpfr precision (adaptive in CLI)
Report shortest row after each; recovery = row == +/-planted.
Usage: python ca_prec.py K SEED
"""
import sys, time, subprocess
sys.path.insert(0, '/tmp')
from construction_a_plant import build
from fpylll import IntegerMatrix, GSO, LLL, BKZ

def shortest(A):
    best = None
    for i in range(A.nrows):
        row = [A[i, j] for j in range(A.ncols)]
        q = sum(x * x for x in row)
        if best is None or q < best[0]:
            best = (q, row)
    return best

k, seed = int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 0
basis, v = build(k, seed)
vq = sum(x * x for x in v)
print(f'k={k} seed={seed} planted_q={vq}', flush=True)

for ft in ['long double', 'mpfr']:
    A = IntegerMatrix.from_matrix(basis)
    try:
        M = GSO.Mat(A, float_type=ft)
        print(f'{ft}: actual float_type={M.float_type}', flush=True)
        M.update_gso()
        t = time.time()
        LLL.Reduction(M)()
        q, row = shortest(A)
        print(f'{ft} LLL: shortest_q={q} recovered={(row == v) or (row == [-x for x in v])} wall={time.time()-t:.1f}s', flush=True)
    except Exception as e:
        print(f'{ft} FAIL {type(e).__name__}: {str(e)[:160]}', flush=True)

# CLI mpfr
with open('/tmp/ca_basis.txt', 'w') as f:
    for r in basis:
        f.write(' '.join(map(str, r)) + '\n')
for prec in ['longdouble', '256']:
    t = time.time()
    try:
        cmd = ['fplll', '-a', 'lll', '-l', '0.99', '-f', 'longdouble', '/tmp/ca_basis.txt'] if prec == 'longdouble' else \
              ['fplll', '-a', 'lll', '-l', '0.99', '-f', 'mpfr', '-p', prec, '/tmp/ca_basis.txt']
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1200)
        rows = []
        for line in r.stdout.splitlines():
            s = line.strip().strip('[]')
            if s.split():
                try:
                    rows.append(list(map(int, s.split())))
                except ValueError:
                    pass
        if rows:
            qq = min(sum(x * x for x in row) for row in rows)
            print(f'CLI mpfr-{prec}: rows={len(rows)} shortest_q={qq} wall={time.time()-t:.1f}s rc={r.returncode}', flush=True)
        else:
            print(f'CLI mpfr-{prec}: no rows rc={r.returncode} err={r.stderr[:200]!r}', flush=True)
    except Exception as e:
        print(f'CLI mpfr-{prec} FAIL {e}', flush=True)
print('done', flush=True)
