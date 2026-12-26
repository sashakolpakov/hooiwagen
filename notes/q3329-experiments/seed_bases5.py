"""Seeded basis v2: correct unimodular completion via U^{-1}.

Steps: exact coords c of smith vector in frame basis (CRT, verified);
column extgcd ops -> U with c^T U = e1^T; Uinv via modular inverses + CRT
(verified U Uinv = I exactly); seeded rows = Uinv @ B (row0 = smith).
Usage: python seed_bases5.py DIM FRAME_DIR SMITH_FILE
"""
import sys, glob, math
import numpy as np
from pathlib import Path
sys.path.insert(0, '/home/ubuntu/hooiwagen-gmp-fix-20261221/submissions')
from verification import parse_vector

def pick(d):
    cands = []
    for pat in ('terminal.basis', 'best-phase-approx.basis', 'best-approx.basis', 'tour-*.basis', 'best-outside.basis'):
        cands += glob.glob(f'{d}/width-*/{pat}')
    return max(cands, key=lambda p: Path(p).stat().st_mtime) if cands else None

def coords_mod(rows, v, mod):
    n = len(rows)
    A = np.empty((n, n + 1), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            A[i, j] = rows[j][i] % mod
        A[i, n] = v[i] % mod
    where = [-1] * n
    row = 0
    for col in range(n):
        sel = -1
        for i in range(row, n):
            if A[i, col] % mod:
                sel = i; break
        if sel == -1:
            continue
        A[[row, sel]] = A[[sel, row]]
        where[col] = row
        inv = pow(int(A[row, col]), -1, mod)
        A[row] = (A[row] * inv) % mod
        for i in range(n):
            if i != row and A[i, col] % mod:
                A[i] = (A[i] - A[i, col] * A[row]) % mod
        row += 1
    c = [0] * n
    for i in range(n):
        if where[i] == -1:
            return None
        c[i] = int(A[where[i], n])
    return c

def primes_desc(limit=999983, count=40):
    sieve = bytearray(b'\x01') * (limit + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b'\x00' * len(sieve[i*i::i])
    return [i for i in range(limit, 900000, -1) if sieve[i]][:count]

def crt(residues, mods):
    x = residues[0]; M = mods[0]
    for r, m in zip(residues[1:], mods[1:]):
        t = ((r - x) * pow(M, -1, m)) % m
        x += M * t; M *= m
    return x - M if x > M // 2 else x

def extgcd(a, b):
    if b == 0:
        return (a, 1, 0)
    g, s1, t1 = extgcd(b, a % b)
    return (g, t1, s1 - (a // b) * t1)

def inv_mod_prime(U, mod):
    n = len(U)
    A = np.empty((n, 2 * n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            A[i, j] = int(U[i][j]) % mod
        A[i, n + i] = 1
    for col in range(n):
        sel = -1
        for i in range(col, n):
            if A[i, col] % mod:
                sel = i; break
        if sel == -1:
            return None
        A[[col, sel]] = A[[sel, col]]
        inv = pow(int(A[col, col]), -1, mod)
        A[col] = (A[col] * inv) % mod
        for i in range(n):
            if i != col and A[i, col] % mod:
                A[i] = (A[i] - A[i, col] * A[col]) % mod
    return [[int(x) for x in row[n:]] for row in A]

def main():
    dim, fdir, svec = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    frame = pick(fdir)
    rows = [list(map(int, l.split())) for l in open(frame) if l.split()]
    smith = parse_vector(open(svec).read())
    n = len(rows)
    print(f'dim={dim} frame={frame} n={n}', flush=True)
    primes = primes_desc(count=900)
    residues, used, coords = [], [], None
    for mod in primes:
        c = coords_mod(rows, smith, mod)
        if c is None:
            continue
        residues.append(c); used.append(mod)
        if len(used) >= 6 and len(used) % 2 == 0:
            cand = [crt([r[i] for r in residues], used) for i in range(n)]
            if all(sum(cand[j] * rows[j][i] for j in range(n)) == smith[i] for i in range(n)):
                coords = cand; print(f'coords exact with {len(used)} primes', flush=True); break
    if coords is None:
        print('COORD SOLVE FAILED'); return 1
    g = 0
    for x in coords: g = math.gcd(g, x)
    print(f'coords gcd={g} maxabs={max(abs(x) for x in coords)}', flush=True)
    if g != 1:
        print('NOT PRIMITIVE'); return 1
    c = coords[:]
    U = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for i in range(1, n):
        if c[i] == 0:
            continue
        gg, s, t = extgcd(c[0], c[i])
        a0, ai = c[0], c[i]
        for r in range(n):
            u0, ui = U[r][0], U[r][i]
            U[r][0] = s * u0 + t * ui
            U[r][i] = -(ai // gg) * u0 + (a0 // gg) * ui
        c[0] = gg; c[i] = 0
    assert abs(c[0]) == 1 and all(x == 0 for x in c[1:])
    if c[0] == -1:
        for r in range(n):
            U[r][0] = -U[r][0]
    # U^{-1} via modular inverses + CRT (incremental, verify exactly)
    inv_res, used2 = [], []
    Uinv = None
    for mod in primes:
        im = inv_mod_prime(U, mod)
        if im is None:
            continue
        inv_res.append(im); used2.append(mod)
        if len(used2) >= 100 and len(used2) % 20 == 0:
            cand = [[crt([inv_res[k][i][j] for k in range(len(used2))], used2)
                     for j in range(n)] for i in range(n)]
            # verify U @ cand == I (sample full check with Python ints via numpy object)
            Uo = np.array(U, dtype=object); Co = np.array(cand, dtype=object)
            prod = Uo @ Co
            ok = all(prod[i, j] == (1 if i == j else 0) for i in range(n) for j in range(n))
            print(f'Uinv CRT {len(used2)} primes exact={ok}', flush=True)
            if ok:
                Uinv = cand; break
    if Uinv is None:
        print('UINV FAILED'); return 1
    Bo = np.array(rows, dtype=object); To = np.array(Uinv, dtype=object)
    seeded = To @ Bo
    assert [int(x) for x in seeded[0]] == smith, 'row0 mismatch'
    out = f'/tmp/seed{dim}u.basis'
    with open(out, 'w') as f:
        for r in seeded:
            f.write(' '.join(str(int(x)) for x in r) + '\n')
    print('SEEDED ->', out, 'maxbits', max(int(x).bit_length() for r in seeded for x in r))
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
