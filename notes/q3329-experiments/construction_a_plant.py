"""Off-runner planted-error Construction-A experiment at q=3329.

Lambda = {x in Z^k : H x = 0 mod q}, H random (k/2)xk over F_q with a
planted kernel vector v in {-1,0,1}^k (weight ~k/3). Index [Z^k:Lambda]
= q^{k/2} (e.g. 3329^256 at k=512) -- outside the runner wire format.
Attack: LLL, then BKZ tours of block 20/40 (fpylll, remote venv).
Recovery = a reduced row equals +/-v.
Usage: python construction_a_plant.py K SEED [timeout handled by caller]
"""
import sys, random, time
import numpy as np
from fpylll import IntegerMatrix, GSO, LLL, BKZ

Q = 3329

def rref(H):
    H = H.copy() % Q
    rows, cols = H.shape
    pivots, r = [], 0
    for c in range(cols):
        if r >= rows:
            break
        piv = next((i for i in range(r, rows) if H[i, c] % Q), None)
        if piv is None:
            continue
        H[[r, piv]] = H[[piv, r]]
        H[r] = H[r] * pow(int(H[r, c]), -1, Q) % Q
        for i in range(rows):
            if i != r and H[i, c] % Q:
                H[i] = (H[i] - H[i, c] * H[r]) % Q
        pivots.append(c)
        r += 1
    return H, pivots

def build(k, seed):
    rng = random.Random(seed)
    w = max(2, k // 3)
    supp = sorted(rng.sample(range(k), w))
    v = [0] * k
    for i in supp:
        v[i] = rng.choice((-1, 1))
    H = np.array([[rng.randrange(Q) for _ in range(k)] for _ in range(k // 2)], dtype=np.int64)
    # force H v = 0: solve column supp[0] from the rest (v[supp[0]] = +/-1)
    i0 = supp[0]
    rest = (H @ np.array(v, dtype=np.int64)) - H[:, i0] * v[i0]
    H[:, i0] = (-rest * v[i0]) % Q  # v[i0]=+-1, inverse = itself
    assert all(int(x) % Q == 0 for x in H @ np.array(v, dtype=np.int64))
    R, pivots = rref(H)
    free = [c for c in range(k) if c not in pivots]
    basis = []
    for f in free:
        row = [0] * k
        row[f] = 1
        for ri, pc in enumerate(pivots):
            val = (-int(R[ri, f])) % Q
            row[pc] = val if val <= Q // 2 else val - Q
        basis.append(row)
    for pc in pivots:
        row = [0] * k
        row[pc] = Q
        basis.append(row)
    return basis, v

def shortest(A):
    best = None
    for i in range(A.nrows):
        row = [A[i, j] for j in range(A.ncols)]
        q = sum(x * x for x in row)
        if best is None or q < best[0]:
            best = (q, row)
    return best

def main():
    k, seed = int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 0
    t0 = time.time()
    basis, v = build(k, seed)
    vq = sum(x * x for x in v)
    A = IntegerMatrix.from_matrix(basis)
    print(f'k={k} seed={seed} built in {time.time()-t0:.1f}s planted_q={vq} weight={sum(1 for x in v if x)}', flush=True)
    try:
        M = GSO.Mat(A, float_type='mpfr', precision=192)
    except Exception:
        M = GSO.Mat(A)
    M.update_gso()
    for name in ['LLL', 'BKZ20', 'BKZ40']:
        t = time.time()
        M.update_gso()
        if name == 'LLL':
            LLL.Reduction(M)()
        else:
            b = 20 if name == 'BKZ20' else 40
            try:
                param = BKZ.Param(block_size=b, strategies=BKZ.DEFAULT_STRATEGY)
            except Exception:
                param = BKZ.Param(block_size=b)
            BKZ.Reduction(M, param)()
        q, row = shortest(A)
        hit = (row == v) or (row == [-x for x in v])
        print(f'{name}: shortest_q={q} recovered={hit} wall={time.time()-t:.1f}s', flush=True)
        if hit:
            break
    print(f'total_wall={time.time()-t0:.1f}s')

if __name__ == '__main__':
    main()
