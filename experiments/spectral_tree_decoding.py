"""Exact coefficient-tree SVP/CVP replay. Requires Python 3 and SymPy.

Run python3 experiments/spectral_tree_decoding.py. Site j consists of either
one coefficient or the two coefficients (x_j,y_j) of the graph y=h x.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

from sympy import Matrix, eye

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'manuscript' / 'dyadic-decoding'))
from block_decode import direct_ball  # rational LDL in an independently supplied basis


def roots_in_order(n, p, omega, reverse):
    assert pow(omega, n, p) == p-1 and n & (n-1) == 0
    width = n.bit_length()-1
    indices = [int(format(i, f'0{width}b')[::-1], 2) if reverse else i for i in range(n)]
    return [pow(omega, 2*i+1, p) for i in indices]


def make_model(kind, n, p, omega, reverse=True):
    roots = roots_in_order(n, p, omega, reverse)
    k = (n+1)//3
    if kind == 'graph':
        labels = [2 if i < k else 5 for i in range(n)]
        rows = [(r, h) for r, h in zip(roots, labels)]
        cols = [[tuple(-h*pow(r, j, p) % p for r, h in rows),
                 tuple(pow(r, j, p) for r, h in rows)] for j in range(n)]
    else:
        labels = [i < k or n//2 <= i < n-k for i in range(n)]
        assert all(a != b for a, b in zip(labels, reversed(labels)))
        selected = [r for r, flag in zip(roots, labels) if flag]
        cols = [[tuple(pow(r, j, p) for r in selected)] for j in range(n)]
    return roots, labels, cols


def reduce_vector(vector, pivots, p):
    result = list(vector)
    for j, row in pivots:
        a = result[j]
        if a:
            result = [(s-a*t) % p for s, t in zip(result, row)]
    return tuple(result)


def echelon(columns, p):
    pivots = []
    for c in columns:
        v = reduce_vector(c, pivots, p)
        if any(v):
            j = next(j for j, a in enumerate(v) if a)
            inv = pow(v[j], -1, p)
            pivots.append((j, tuple(inv*a % p for a in v)))
            pivots.sort()
    return pivots


def restricted_basis(cols, indices, p):
    return echelon((v for j in indices for v in cols[j]), p)


def fiber_dimension(roots, labels, b, p, lanes):
    fibers = defaultdict(set)
    for r, label in zip(roots, labels):
        fibers[pow(r, b, p)].add(label)
    return lanes*sum(len(labels_here) > 1 for labels_here in fibers.values())


def add(s, t, p):
    return tuple((a+b) % p for a, b in zip(s, t))


def update(table, key, cost, ways, witness):
    old = table.get(key)
    if old is None or cost < old[0]:
        table[key] = (cost, ways, witness)
    elif cost == old[0]:
        table[key] = (cost, old[1]+ways, old[2])


def nearest_in_residue(residue, target, den, p):
    lo = residue + p*((target-den*residue)//(den*p))
    choices = (lo, lo+p)
    gap = min(abs(den*x-target) for x in choices)
    return [x for x in choices if abs(den*x-target) == gap]


def leaf_table(columns, target, den, p, complement, svp):
    lanes, rows = len(columns), len(columns[0])
    table = {}
    for residue in product(range(p), repeat=lanes):
        s = tuple(sum(c[j]*x for c, x in zip(columns, residue)) % p for j in range(rows))
        if any(reduce_vector(s, complement, p)):
            continue
        options = [nearest_in_residue(a, t, den, p) for a, t in zip(residue, target)]
        for x in product(*options):
            cost = sum((den*d-t)**2 for d, t in zip(x, target))
            update(table, (s, svp and any(x)), cost, 1, (x,))
        if svp and not any(residue):
            # Besides zero, this residue attains its least nonzero norm at ±p e_i.
            first = (p,)+(0,)*(lanes-1)
            update(table, (s, True), (den*p)**2, 2*lanes, (first,))
    return table


def tree_solve(model, p, target=None, den=1):
    roots, labels, cols = model
    n, lanes = len(cols), len(cols[0])
    check_rank = len(cols[0][0])
    svp = target is None
    if svp:
        target = [0]*(n*lanes)
    assert len(target) == n*lanes and den > 0
    dims, transitions = {}, 0

    def node(j, b):
        nonlocal transitions
        indices = range(j, n, b)
        complement = restricted_basis(cols, (k for k in range(n) if k % b != j), p)
        dim = len(restricted_basis(cols, indices, p))+len(complement)-check_rank
        assert dim == fiber_dimension(roots, labels, b, p, lanes)
        dims[b] = dim
        if b == n:
            table = leaf_table(cols[j], target[lanes*j:lanes*(j+1)], den, p, complement, svp)
        else:
            left, right = node(j, 2*b), node(j+b, 2*b)
            right_by_remainder = defaultdict(list)
            for (s, nonzero), data in right.items():
                minus = tuple(-a % p for a in reduce_vector(s, complement, p))
                right_by_remainder[minus].append((s, nonzero, data))
            table = {}
            for (s, nonzero), (cost, ways, witness) in left.items():
                rem = reduce_vector(s, complement, p)
                for t, other_nz, (other_cost, other_ways, other_witness) in right_by_remainder[rem]:
                    transitions += 1
                    key = (add(s, t, p), nonzero or other_nz)
                    total = cost+other_cost
                    if key not in table or total <= table[key][0]:
                        combined = tuple(value for pair in zip(witness, other_witness) for value in pair)
                        update(table, key, total, ways*other_ways, combined)
        assert len({s for s, nonzero in table}) == p**dim
        return table

    result = node(0, 1)[((0,)*check_rank, svp)]
    cost, ways, word = result
    witness = tuple(a for site in word for a in site)
    assert not svp or any(witness)
    assert sum((den*a-t)**2 for a, t in zip(witness, target)) == cost
    return Fraction(cost, den**2), ways, witness, tuple(dims[b] for b in sorted(dims)), transitions


def integer_basis(kind, roots, labels, p):
    """Build a full-rank integral basis by polynomial arithmetic, independently of tree cuts."""
    n = len(roots)
    if kind == 'graph':
        h = [sum(a*pow(r, -j, p) for r, a in zip(roots, labels))*pow(n, -1, p) % p
             for j in range(n)]
        # Column j of multiplication by h is X^j h mod X^n+1.
        b = Matrix.zeros(2*n)
        for j in range(n):
            b[2*j, 2*j], b[2*j+1, 2*j+1] = 1, p
            for i in range(n):
                b[2*i+1, 2*j] = h[(i-j) % n] * (1 if i >= j else -1)
        index = p**n
    else:
        polynomial = [1]
        for r, checked in zip(roots, labels):
            if checked:
                xg = [0]+polynomial
                polynomial = [(x-r*y) % p for x, y in zip(xg, polynomial+[0])]
        degree = len(polynomial)-1
        b = p*eye(n)
        for j in range(n-degree):
            b[:, j+degree] = Matrix([0]*j + polynomial + [0]*(n-j-degree-1))
        index = p**degree
    assert abs(b.det()) == index
    return b


def exercise(kind):
    n, p, omega = 8, 17, 3
    model = make_model(kind, n, p, omega)
    roots, labels, cols = model
    basis = integer_basis(kind, roots, labels, p)
    parity = Matrix([col for site in cols for col in site]).T
    assert all(x % p == 0 for x in parity*basis)
    assert parity.rows == len(echelon([c for site in cols for c in site], p))
    # Deterministic translated targets, one generic plus one exact bisector.
    numerators = [((19*j+3*j*j+8) % 71)-31 for j in range(basis.rows)]
    shortest = tree_solve(model, p)
    for label, t, den in [('SVP', None, 1), ('CVP', numerators, 7),
                          ('midpoint', list(shortest[2]), 2)]:
        result = shortest if t is None else tree_solve(model, p, t, den)
        cost, count, witness, dims, transitions = result
        assert all(x.is_Integer for x in basis.inv()*Matrix(witness))
        if label == 'CVP':
            assert any(witness)
        if label == 'midpoint':
            assert count == 2 and cost == shortest[0]/4
        coord = None if t is None else [Fraction(a, den) for a in t]
        assert direct_ball(basis, coord, cost) == (cost, count)
        print(f'{kind:5s} {label:8s} cost={str(cost):>7s}  optima={count:3d}  '
              f'cut dimensions={dims}  flag-transitions={transitions}  witness={witness}')


def width_only():
    n, p, omega = 64, 257, 9
    for kind in ('graph', 'code'):
        for reverse in (True, False):
            roots, labels, cols = make_model(kind, n, p, omega, reverse)
            dims = []
            for t in range(n.bit_length()):
                b = 2**t
                # Negacyclic rotation transports the residue-0 node to each sibling.
                actual = (len(restricted_basis(cols, range(0, n, b), p))
                          + len(restricted_basis(cols, (j for j in range(n) if j % b), p))
                          - len(cols[0][0]))
                assert actual == fiber_dimension(roots, labels, b, p, len(cols[0]))
                dims.append(actual)
            print(f'{kind:5s} width only, n={n}, p={p}, reversed roots={reverse}: {dims}')


if __name__ == '__main__':
    exercise('graph')
    exercise('code')
    width_only()
