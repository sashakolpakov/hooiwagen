"""Exact quartic profile-reflection replay. Requires Python, NumPy, SymPy and PARI/GP.

Run python3 experiments/profile_residue_reflection.py. The marked automorphisms
are computed from the integral graph Grams, independently of the shell oracle.
"""
import ast
from collections import deque
from itertools import combinations, product
from math import isqrt, lcm
import subprocess

import numpy as np
import sympy as sp


Z = sp.Matrix([[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
I = sp.eye(4)
THETA = Z + Z.T
H = 3 * I + THETA
J = sp.diag(Z, Z, Z)
ZERO = (0, 0)


def mult(v):
    return sum((int(a) * Z**j for j, a in enumerate(v)), sp.zeros(4))


def array(m):
    return np.array(m.tolist(), dtype=np.int64)


def scaled(m):
    den = lcm(*(int(sp.denom(x)) for x in m))
    return array(den * m), den


def ordinary_group(g):
    gm = '[' + ';'.join(','.join(map(str, g.row(k))) for k in range(g.rows)) + ']'
    script = ('G=' + gm + '; u=qfauto(G); print(u[1]); '
              'for(j=1,#u[2],print(vector(matsize(G)[1],i,Vec(u[2][j][i,])))); quit;\n')
    proc = subprocess.run(['gp', '-fq', '-s', '64000000'], input=script,
                          capture_output=True, text=True, check=True)
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    order, *lines = proc.stdout.splitlines()
    return int(order), [np.array(ast.literal_eval(z), dtype=np.int64) for z in lines]


def marked_group(g):
    """Centralize J in the full ordinary group by exact Schreier traversal."""
    order, gens = ordinary_group(g)
    # Every matrix appearing in the Schreier traversal is an isometry of G.
    # A_ij² <= (G^-1)_ii G_jj bounds entries before each int64 product.
    maxentry = isqrt(int(sp.ceiling(max(g.diagonal()) * max(g.inv().diagonal())))) + 1
    assert 12 * maxentry**2 < 2**62
    ident = np.eye(12, dtype=np.int64)
    jj = array(J)
    gens = [(a, array(sp.Matrix(a).inv())) for a in gens]
    paths = {jj.tobytes(): (ident, ident)}
    pending = deque([jj])
    stabilizers = {}
    while pending:
        cur = pending.popleft()
        path, path_inv = paths[cur.tobytes()]
        for a, inv in gens:
            nxt = a @ cur @ inv
            key = nxt.tobytes()
            if key not in paths:
                paths[key] = (a @ path, path_inv @ inv)
                pending.append(nxt)
            else:
                stab = paths[key][1] @ a @ path
                stabilizers[stab.tobytes()] = stab
    expected = order // len(paths)
    assert expected * len(paths) == order
    group = {ident.tobytes(): ident}
    selected = []
    for generator in stabilizers.values():
        if generator.tobytes() in group:
            continue
        selected.append(generator)
        pending = deque(group.values())
        while pending:
            cur = pending.popleft()
            for a in selected:
                nxt = cur @ a
                key = nxt.tobytes()
                if key not in group:
                    group[key] = nxt
                    pending.append(nxt)
        if len(group) == expected:
            break
    assert len(group) == expected
    return group.values()


def field_rotate(z, root_trace):
    a, b = z
    return (-b % 7, (a + root_trace * b) % 7)


def residue(v, c):
    a = b = 0
    for coeff in reversed(v):
        a, b = field_rotate((a, b), c)
        a = (a + int(coeff)) % 7
    return a, b


def pair_residue(v, c):
    return residue(v[:4], c), residue(v[4:], c)


def rotated(v, j):
    v = tuple(v)
    for _ in range(j):
        v = (-v[-1], *v[:-1])
    return v


def transport(v, move):
    swap, j, k = move
    left, right = v[:4], v[4:]
    if swap:
        left, right = right, left
    return rotated(left, j) + rotated(right, k)


def orbit_representatives(c):
    """Independent signed rotations and track swap preserve the physical profile."""
    elts = list(product(range(7), repeat=2))
    todo = set(product(elts, repeat=2))
    while todo:
        rep = min(todo)
        lifts = (*rep[0], 0, 0, *rep[1], 0, 0)
        moves = {}
        for move in product(range(2), range(8), range(8)):
            y = transport(lifts, move)
            moves.setdefault(pair_residue(y, c), move)
        assert moves.keys() <= todo
        todo.difference_update(moves)
        yield rep, moves


def direct_shell():
    # For this Hermitian profile the normalized trace is exactly 3. The
    # complete integral ball through 3 has three signed units at its top.
    shell = set()
    for idx in combinations(range(8), 3):
        for signs in product((-1, 1), repeat=3):
            v = [0] * 8
            for j, a in zip(idx, signs):
                v[j] = a
            a, b = mult(v[:4]), mult(v[4:])
            if a.T * a + b.T * b == H:
                shell.add(tuple(v))
    return shell


def graph_basis(rep, delta):
    lift = lambda v: mult((*v, 0, 0))
    basis = sp.diag(I, delta, delta)
    basis[4:8, :4], basis[8:, :4] = lift(rep[0]), lift(rep[1])
    return basis


def recover(rep, c, s, delta):
    basis = graph_basis(rep, delta)
    ambient = sp.diag(s, I, I)
    gram = basis.T * ambient * basis
    assert basis * J == J * basis
    group = marked_group(gram)
    invcol, den = scaled(basis.inv()[:, 0])
    scale, common = scaled(sp.diag(*([((s + H) * s.inv() / 2)] * 2)))
    basis_np = array(basis)
    max_u = 1 + isqrt(int(sp.ceiling(max(gram.diagonal()) * max(gram.inv().diagonal()))))
    product_bound = 12**3 * max_u
    for mat in (basis_np, invcol, scale):
        product_bound *= max(1, int(np.max(np.abs(mat))))
    assert product_bound < 2**62
    recovered = set()
    for u in group:
        # Extract x from U21(1) via (s+h)/(2s), in ambient coordinates.
        num = scale @ ((basis_np @ u @ invcol)[4:])
        divisor = den * common
        if np.any(num % divisor):
            continue
        x = tuple(map(int, (num // divisor).flat))
        if sum(a*a for a in x) != 3 or pair_residue(x, c) != rep:
            continue
        a, b = mult(x[:4]), mult(x[4:])
        if a.T*a + b.T*b != H:
            continue
        line = sp.Matrix.vstack(I, a, b)
        refl = 2 * line * (s + H).inv() * line.T * ambient - sp.eye(12)
        if basis * sp.Matrix(u) != refl * basis:
            continue
        assert refl**2 == sp.eye(12) and refl.T * ambient * refl == ambient
        recovered.add(x)
    return recovered, len(group)


def check_planted_reflection(planted, c, s, delta):
    # The input (0,0,delta) belongs to every residue graph. Its first
    # output is beta*delta, a residue unit because the last planted lane is 1.
    a, b = mult(planted[:4]), mult(planted[4:])
    line = sp.Matrix.vstack(I, a, b)
    refl = 2 * line * (s+H).inv() * line.T * sp.diag(s, I, I) - sp.eye(12)
    key = pair_residue(planted, c)
    basis = graph_basis(key, delta)
    marked = basis.inv() * refl * basis
    assert all(v.is_Integer for v in marked) and marked*marked == sp.eye(12)
    common_input = sp.Matrix.vstack(sp.zeros(8, 1), delta[:, 0])
    result = refl * common_input
    assert all(v.is_Integer for v in result)
    first, left, right = (residue(result[i:i+4], c) for i in (0, 4, 8))
    assert first != ZERO
    def fmul(x, y):
        return ((x[0]*y[0]-x[1]*y[1]) % 7,
                (x[1]*y[0]+x[0]*y[1]+c*x[1]*y[1]) % 7)
    elts = list(product(range(7), repeat=2))
    compatible = {(x, y) for x, y in product(elts, repeat=2)
                  if fmul(x, first) == left and fmul(y, first) == right}
    assert compatible == {key}


def run(s, delta, c, shell, label):
    assert abs(delta.det()) == 49
    # R/(delta) = F7[Z]/(Z²-cZ+1); 5 is a quadratic nonresidue.
    assert (c*c-4) % 7 not in {i*i % 7 for i in range(7)}
    beta_d = 2*(s+H).inv()*delta
    assert all(x.is_Integer for x in beta_d) and residue(beta_d[:, 0], c) != ZERO
    # This proves the exact denominator ideal of 2/(s+h) is (delta).
    planted = (1, 1, 0, 0, 1, 0, 0, 0)
    assert planted in shell
    check_planted_reflection(planted, c, s, delta)
    truth = {}
    for x in shell:
        truth.setdefault(pair_residue(x, c), set()).add(x)
    output = {}
    sizes = []
    total = 0
    for rep, moves in orbit_representatives(c):
        vectors, size = recover(rep, c, s, delta)
        sizes.append(size)
        for key, move in moves.items():
            out = {transport(v, move) for v in vectors}
            assert out == truth.get(key, set()), (label, key, out, truth.get(key))
            if out:
                output[key] = out
        total += len(moves)
    assert len(sizes) == 28 and total == 49**2 and set.union(*output.values()) == shell
    print(f's={label}  residue maps={total}  PARI graph orbits={len(sizes)}  '
          f'positive residues={len(output)}  empty={total-len(output)}  '
          f'profile vectors={len(shell)}  marked group orders={sorted(set(sizes))}')


if __name__ == '__main__':
    words = direct_shell()
    run(I, 3*I-THETA, 3, words, '1')
    run(H, H, -3, words, 'h')
