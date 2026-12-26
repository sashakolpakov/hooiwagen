"""Per-tour BKZ driver for the planted Construction-A basis.

Unlike the CLI stage driver (timeout loses the whole tour), this loops
BKZ tours with max_loops=1, saving the basis after every completed tour
and printing the shortest row norm. Partial progress is never lost.
Usage: python ca_bkz_tours.py BASIS OUTPREFIX BLOCK [MAXTOURS]
"""
import sys, time
from fpylll import IntegerMatrix, GSO, LLL, BKZ

basis_file, outprefix = sys.argv[1], sys.argv[2]
block = int(sys.argv[3]) if len(sys.argv) > 3 else 20
maxtours = int(sys.argv[4]) if len(sys.argv) > 4 else 100
rows = [list(map(int, l.split())) for l in open(basis_file) if l.split()]
A = IntegerMatrix.from_matrix(rows)
M = GSO.Mat(A)
M.update_gso()

def shortest(M):
    return min(sum(int(M.B[i][j]) ** 2 if False else 0 for j in range(0)) or
               sum(int(A[i, j]) ** 2 for j in range(A.ncols)) for i in range(A.nrows))

def save(tag):
    with open(f'{outprefix}_{tag}.basis', 'w') as f:
        for i in range(A.nrows):
            f.write(' '.join(str(int(A[i, j])) for j in range(A.ncols)) + '\n')

print(f'start shortest={shortest(A)} block={block}', flush=True)
_lll = LLL.Reduction(M)
red = BKZ.Reduction(M, _lll, BKZ.Param(block_size=block, max_loops=1,
                                       strategies='/usr/share/libfplll8/strategies/default.json'))
for t in range(maxtours):
    t0 = time.time()
    red()
    s = shortest(A)
    save(f't{t+1}')
    print(f'tour {t+1}: shortest={s} wall={time.time()-t0:.1f}s', flush=True)
print('done', flush=True)
