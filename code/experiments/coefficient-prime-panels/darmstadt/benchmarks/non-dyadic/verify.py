"""Replay the complete ordinary coefficient-norm shells on the six organizer inputs."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile

from flint import fmpz_mat as Matrix

HERE = Path(__file__).resolve().parent


def integers(line):
    return [int(x) for x in re.findall(r"-?\d+", line)]


def original(record, conductor):
    raw = record["input_text"]
    assert hashlib.sha256(raw.encode()).hexdigest() == record["sha256"]
    lines = raw.splitlines()
    n, m, seed = integers(lines[-2])
    assert (m, seed, len(lines)) == (conductor, 0, n + 3)
    rows = [integers(line) for line in lines[:n]]
    modulus = rows[0][0]
    root = -rows[1][0] % modulus
    powers = [pow(root, i, modulus) for i in range(n)]
    for i, row in enumerate(rows):
        assert row == [modulus if i == 0 else -powers[i] % modulus] + [
            int(j == i) for j in range(1, n)]
    polynomial = integers(lines[-1])
    expected = ([int(j in (0, 27, 54)) * (-1 if j == 27 and m == 162 else 1)
                 for j in range(55)] if n == 54 else
                [1 if m == n + 1 else (-1)**j for j in range(n + 1)])
    assert polynomial == expected
    assert sum(a*pow(root, j, modulus) for j, a in enumerate(polynomial)) % modulus == 0
    assert Matrix(rows).det() == modulus
    return Matrix(rows), modulus, powers


def positive(matrix):
    # Real eigenvalues; det(tI+matrix) has positive coefficients iff all are positive.
    assert matrix == matrix.transpose()
    assert all(c > 0 for c in (-matrix).charpoly())


def shift(row, sign):
    values = [sign**i * x for i, x in enumerate(row)]
    return [sign**i * ((values[i-1] if i else 0) - values[-1]) for i in range(len(row))]


def run(conductor, record, exe):
    organizer, modulus, powers = original(record, conductor)
    n = len(powers)
    basis = Matrix(record["basis"])
    assert basis.nrows() == basis.ncols() == n and abs(basis.det()) == modulus
    assert all(a % modulus == 0 for a in (basis * Matrix(n, 1, powers)).entries())
    gram = basis * basis.transpose()
    cap = record["cap"]
    order = record["order"]
    tri = Matrix(record["triangle"])
    scale = int(tri[0, 0])
    assert all(tri[i,i] == scale and all(tri[i,j] == 0 for j in range(i)) for i in range(n))
    weights = [record["base"], record["weighted"]]
    forms = [tri.transpose()*Matrix([[a*b for a in row] for b,row in zip(w,tri.tolist())])
             for w in weights]
    if order == 1:
        assert weights[0] == weights[1]
        positive(scale**2 * gram - forms[0])
        bounding = gram
    else:
        assert order == n + 1
        sign = 1 if conductor == order else -1
        identity = Matrix([[int(i == j) for j in range(n)] for i in range(n)])
        action = Matrix([shift(row, sign) for row in identity.tolist()])
        rotated = basis * action
        rational = rotated * basis.inv()
        change = Matrix(n,n,[int(v) for v in rational.entries()])
        assert change*basis == rotated and action**order == identity
        direction = basis * Matrix(n,1,[sign**i for i in range(n)])
        bounding = order*gram - direction*direction.transpose()
        assert bounding == change*bounding*change.transpose()
        positive(bounding)
        positive(scale**2*bounding - order*forms[0])
        current = forms[1]
        total = current
        for _ in range(1, order):
            current = change*current*change.transpose()
            total = total + current
        assert change*current*change.transpose() == forms[1]
        positive(order*scale**2*gram - total)
    inverse = bounding.inv()
    limits = [math.isqrt(int(cap*order*inverse[j,j])) for j in range(n)]
    packet = [[n,scale,cap], *weights,limits,*record["triangle"]]
    wire = "\n".join(" ".join(map(str,row)) for row in packet)+"\n"
    child = subprocess.run([exe], input=wire, text=True, capture_output=True, check=True)
    nodes, leaves, cpu = child.stderr.split()
    vectors = [tuple(map(int,line.split())) for line in child.stdout.splitlines()]
    assert len(set(vectors)) == len(vectors) == int(leaves)
    shell = set()
    for coefficients in vectors:
        assert len(coefficients) == n and (not any(coefficients) or next(x for x in reversed(coefficients) if x)<0)
        row = list(map(int,(Matrix([coefficients])*basis).entries()))
        before = row.copy()
        for _ in range(order):
            assert sum(a*b for a,b in zip(row,powers)) % modulus == 0
            if 0 < sum(x*x for x in row) <= cap:
                shell.update((tuple(row),tuple(-x for x in row)))
            if order > 1:
                row = shift(row,sign)
        assert row == before
    assert len(shell) == record["through"]
    minimum = min(sum(x*x for x in row) for row in shell)
    least = {row for row in shell if sum(x*x for x in row) == minimum}
    word = tuple(record["word"])
    assert least == {word,tuple(-x for x in word)} and len(least) == 2
    print(f"m={conductor}  q={minimum}  firsts=2  through-cap={len(shell)}  nodes={nodes}  tree-CPU={cpu}s",flush=True)
    return least


def isometry(p, rec):
    h1, modulus, u = original(rec[str(p)],p)
    h2, other, v = original(rec[str(2*p)],2*p)
    assert modulus == other
    exponents = [j for j in range(1,p) if pow(-v[1],j,modulus) == u[1]]
    assert len(exponents) == 1
    k = exponents[0]
    perm = [(k*j+k-1)%p for j in range(p-1)]
    assert sorted(perm) == list(range(p-1))
    def move(row):
        target = [0]*len(row)
        for j,i in enumerate(perm):
            target[i] = (-1)**i * row[j]
        return target
    assert all(sum(a*b for a,b in zip(move(row),v))%modulus == 0 for row in h1.tolist())
    assert sum(x*x for x in move(rec[str(p)]["word"])) == sum(x*x for x in rec[str(2*p)]["word"])
    w = move(rec[str(p)]["word"])
    assert rec[str(2*p)]["word"] in (w,[-x for x in w])
    print(f"m={p} to {2*p}: signed permutation, all original rows, equal index {modulus.bit_length()} bits, both shortest vectors.",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("conductors",type=int,nargs="*",help="Direct searches (default all five)")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without python -O; exact assertions form part of the verifier.")
    rec = json.loads(gzip.decompress((HERE/"cases.json.gz").read_bytes()))
    import os
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"tree"
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3",HERE/"tree.cpp","-o",exe],check=True)
        for m in args.conductors or [81,162,59,118,61]:
            run(m, rec[str(m)],exe)
    for p in (59,61):
        isometry(p,rec)


if __name__ == "__main__":
    main()
