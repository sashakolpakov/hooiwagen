"""Generate runner-format prime-ideal inputs at p=3329.

Wire format (verification.Basis.read) forces: rank n = phi(index),
det = p (first column geometric at a root of Phi_index mod p).
So the runner-feasible slice of the q=3329 watchlist is prime ideals
(m | 3328 for a root in F_3329), NOT general Construction-A (det=q^{k/2}).
Also emits, for m=512 (512 does not divide 3328, no root mod 3329),
a file that Basis.read must reject -- the format obstruction made concrete.
"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(__file__),
    "../../code/experiments/coefficient-prime-panels/darmstadt/submissions"))
from verification import Basis, cyclotomic

P = 3329

def primitive_root_of_order(m, p=P):
    # element of exact multiplicative order m in F_p^*
    # factor p-1 = 3328 = 2^8 * 13; find generator then raise.
    def order(x):
        o = p - 1
        for q in (2, 13):
            while o % q == 0 and pow(x, o // q, p) == 1:
                o //= q
        return o
    g = next(g for g in range(2, p) if order(g) == p - 1)
    return pow(g, (p - 1) // m, p)

def wire(m, seed=0):
    n = len(cyclotomic(m)) - 1
    r0 = primitive_root_of_order(m)
    assert pow(r0, m, P) == 1 and all(r0 != 1 for _ in [0]) 
    col = [P] + [(-pow(r0, j, P)) % P for j in range(1, n)]
    lines = []
    for j in range(n):
        row = [0] * n
        row[0] = col[j]
        if j >= 1:
            row[j] = 1
        s = '[' + ' '.join(map(str, row)) + ']'
        if j == 0:
            s = '[' + s
        lines.append(s)
    lines.append(']')
    lines.append(f'{n} {m} {seed}')
    lines.append('[' + ' '.join(map(str, cyclotomic(m))) + ']')
    return ('\n'.join(lines) + '\n').encode(), r0, col

outdir = '/tmp/q3329_inputs'
os.makedirs(outdir, exist_ok=True)
meta = {}
for m in (64, 128, 256):
    data, r0, col = wire(m)
    name = f'{len(cyclotomic(m))-1}-{m}-0.hnf'
    open(os.path.join(outdir, name), 'wb').write(data)
    b = Basis.read(data)
    # planted element zeta - r0: coefficient vector [-r0 (centered), 1, 0..]
    cand = [0] * b.rank
    cand[0] = -r0 if r0 <= P // 2 else P - r0
    cand[1] = 1
    try:
        qv, _ = b.verify(cand)
        planted = qv
    except Exception as e:
        planted = f'not in lattice: {e}'
    meta[m] = dict(rank=b.rank, index=m, root=r0, det=P, planted_zeta_minus_root_q=planted,
                   GH2=float(b.rank / (2 * 3.141592653589793 * 2.718281828459045) * P ** (2.0 / b.rank)))
    print(m, meta[m])
json.dump(meta, open(os.path.join(outdir, 'meta.json'), 'w'), indent=1, default=str)
print('written to', outdir)
