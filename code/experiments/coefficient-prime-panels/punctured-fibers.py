"""Replay the two rank-64 three-root shells in the coefficient metric."""
import argparse
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from itertools import count
import json
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flint import fmpz, fmpz_mat


SCALE = 1 << 15
WEIGHT = 1 << 10
CASES = [
    (65537, 5, '1b5c009d4b96588ae2c0dff0ef4f626ffb5997e8e09551b6deabe10134bd9799'),
    (1099511628161, 52, '995ccd1b0752b0c35199589838b6ce4e93f608da2b7ccc44834d95280a546c52'),
]

def range_check(data, origin_only=False):
    """Bound the native arithmetic for every center and search branch of this payload."""
    numbers = list(map(int, data.split()))
    limit = 2**63 - 1
    assert max(map(abs, numbers)) <= limit
    stream = iter(numbers)
    p, beta, shift, cap = (next(stream) for _ in range(4))
    assert 1 < p and 0 <= beta < p and 0 <= shift < p and cap > 0
    budget = cap * SCALE**2 * WEIGHT
    # These fixtures lie in the exact-integer range of the double sqrt seed.
    assert budget < 2**52 and (isqrt(budget)+2)**2 <= limit
    max_int = max(budget, max(map(abs, numbers)))
    max_wide = (p-1)**2
    for dimension in ((None,) if origin_only else (32, 16)):
        n = next(stream)
        assert n in (16, 32, 64) and (dimension is None or n == dimension)
        def row():
            return [next(stream) for _ in range(n)]
        basis = [row() for _ in range(n)]
        bounds, weights = row(), row()
        lower = [row() for _ in range(n)]
        forms = [[0]*n for _ in range(n)] if origin_only else [row() for _ in range(n)]
        inverse = [0]*n if origin_only else row()
        assert min(bounds) >= 0 and min(weights) > 0
        # Only the final rank-16 block is searched at nonzero residues.
        residue = p-1 if not origin_only and n == 16 else 0
        rounded = [(residue*abs(v)+p//2)//p for v in inverse]
        max_wide = max(max_wide, residue*max(map(abs, inverse))+p//2)
        if residue:
            assert [sum(inverse[j]*basis[j][h] for j in range(n)) for h in range(n)] == [p]+[0]*(n-1)
        center, leaf = [], []
        for h in range(n):
            column = [abs(r[h]) for r in basis]
            staging = residue + sum(a*b for a,b in zip(rounded, column))
            # The inverse-row identity makes each final basis coefficient a rounding error.
            coordinate = (sum(column)+1)//2 if residue else 0
            center.append(coordinate)
            leaf.append(coordinate + sum(a*b for a,b in zip(bounds, column)))
            max_int = max(max_int, staging)
        max_int = max(max_int, sum(v*v for v in leaf), p+max(leaf), max(rounded), max(bounds)+1)
        for i in range(n):
            error = sum(center)+sum(bounds[i+1:])
            partial = sum(center[h]*abs(forms[h][i]) for h in range(n))
            partial += sum(bounds[j]*abs(lower[j][i]) for j in range(i+1,n))
            radius = isqrt(budget//weights[i])+error
            # The addition of SCALE covers floor_div and the negated lower endpoint.
            max_int = max(max_int, partial+radius+SCALE, partial+SCALE*bounds[i]+error)
        # Accepted z satisfy excess <= isqrt(remaining/weight), so every cost,
        # its intermediate product and the next nonnegative budget fit in budget.
    assert next(stream, None) is None and max_int <= limit and max_wide < 2**127
    return dict(payload_sha256=sha256(data.encode()).hexdigest(),
                signed64_arithmetic_bound=max_int, signed128_arithmetic_bound=max_wide)


def basis_for_check(check, p):
    """LLL is only a preprocessing step. Certify its full row lattice by HNF."""
    n = len(check)
    c = pow(check[0], -1, p)
    rows = [[0] * n for _ in range(n)]
    rows[0][0] = p
    for i in range(1, n):
        rows[i][i] = 1
        rows[i][0] = -(c * check[i] % p)
    original = fmpz_mat(rows)
    basis = original.lll()
    assert original.hnf() == basis.hnf() and abs(basis.det()) == p
    return basis


def gram_schmidt(basis):
    n = basis.nrows()
    gram = basis * basis.transpose()
    lower = [[Fraction(i == j) for j in range(n)] for i in range(n)]
    diagonal = []
    for i in range(n):
        for j in range(i):
            dot = sum(lower[i][k] * lower[j][k] * diagonal[k] for k in range(j))
            lower[i][j] = (Fraction(int(gram[i, j])) - dot) / diagonal[j]
        diagonal.append(int(gram[i, i]) - sum(lower[i][k]**2 * diagonal[k] for k in range(i)))
        assert diagonal[i] > 0
    return gram, lower, diagonal


def exact_child_shell(basis, cap, beta, p):
    """Search the closed child ball with exact rational endpoints at every level."""
    _, lower, diagonal = gram_schmidt(basis)
    rows = [list(map(int, row)) for row in basis.tolist()]
    z = [0] * len(rows)
    shell = []

    def visit(i, remaining):
        if i < 0:
            word = [sum(z[j] * rows[j][h] for j in range(len(z))) for h in range(len(z))]
            grade = sum(x*x for x in word)
            assert grade == cap - remaining
            assert sum(x * pow(beta, j, p) for j, x in enumerate(word)) % p == 0
            if grade:
                assert grade == cap
                shell.append(word)
            return
        off = sum((z[j] * lower[j][i] for j in range(i+1, len(z))), Fraction(0))
        width = isqrt((remaining * off.denominator**2 / diagonal[i]) // 1)
        first = -((width + off.numerator) // off.denominator)
        last = (width - off.numerator) // off.denominator
        for v in range(first, last + 1):
            z[i] = v
            visit(i-1, remaining - diagonal[i] * (v + off)**2)

    visit(len(z)-1, Fraction(cap))
    assert len(shell) == 32
    return shell


def write_search_data(out, basis, p, cap, origin_only=False):
    gram, lower, diagonal = gram_schmidt(basis)
    gram_inv = gram.inv()
    n = basis.nrows()

    def line(values):
        print(*values, file=out)

    print(n, file=out)
    for row in basis.tolist():
        line(row)
    slack = 0 if origin_only else 2
    line(isqrt(int(cap * Fraction(str(gram_inv[i, i])))) + slack for i in range(n))
    weights = [int(x * WEIGHT) for x in diagonal]
    assert min(weights) > 0
    line(weights)
    for row in lower:
        line(x * SCALE // 1 for x in row)
    if origin_only:
        return
    inv = basis.inv()
    inv = [[Fraction(str(inv[i, j])) for j in range(n)] for i in range(n)]
    for h in range(n):
        line(sum(inv[h][j] * lower[j][i] for j in range(i, n)) * SCALE // 1 for i in range(n))
    first_inverse = [p * x for x in inv[0]]
    assert all(x.denominator == 1 for x in first_inverse)
    line(int(x) for x in first_inverse)


def fiber(p):
    assert fmpz(p).is_prime() and p % 128 == 1
    if p > 2**40:
        assert all(not fmpz(x).is_prime() for x in range(2**40+1, p, 128))
    for s in count(2):
        a = pow(s, (p-1)//128, p)
        if pow(a, 64, p) == p-1:
            break
    roots = [pow(a, 1 + 32*i, p) for i in range(4)]
    beta = pow(a, 4, p)
    assert len(set(roots)) == 4 and all(pow(r, 4, p) == beta for r in roots)
    return roots, beta


def pair_input(p, roots, beta, powers, child, cap):
    shift = pow(roots[-1], -1, p)
    pair = basis_for_check([(-shift*x) % p for x in powers] + powers, p)
    data = StringIO()
    print(p, beta, shift, cap, file=data)
    for basis in (pair, child):
        write_search_data(data, basis, p, cap)
    return data.getvalue()


def verify(p, cap, expected_hash, executable):
    roots, beta = fiber(p)
    powers = [pow(beta, j, p) for j in range(16)]
    child = basis_for_check(powers, p)
    shell = exact_child_shell(child, cap, beta, p)
    mixed = None
    if cap >= 7:
        data = pair_input(p, roots, beta, powers, child, cap)
        range_check(data)
        result = subprocess.run([executable], input=data, text=True,
                                stdout=subprocess.PIPE, check=True)
        mixed = json.loads(result.stdout)
        assert mixed['mixed_through_cap'] is False
    # Below 7, four nonzero packets would require at least three of norm squared >= 2.
    original = []
    for v in shell:
        for slot in range(4):
            word = [0]*64
            word[slot::4] = v
            assert sum(x*x for x in word) == cap
            for root in roots[:3]:
                assert sum(x * pow(root, i, p) for i, x in enumerate(word)) % p == 0
            original.append(word)
    assert len(set(map(tuple, original))) == 128
    digest = sha256(json.dumps(sorted(original), separators=(',', ':')).encode()).hexdigest()
    assert digest == expected_hash
    return dict(prime=p, squared_minimum=cap, shortest_vectors=len(original),
                shell_sha256=digest, pair_search=mixed)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable Python assertions to verify the certificates')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit-pair-input', type=Path, metavar='PATH',
                        help='write only the 41-bit pair-search input for a separate native run')
    args = parser.parse_args()
    if args.emit_pair_input:
        p, cap, _ = CASES[1]
        roots, beta = fiber(p)
        powers = [pow(beta, j, p) for j in range(16)]
        child = basis_for_check(powers, p)
        data = pair_input(p, roots, beta, powers, child, cap)
        range_check(data)
        args.emit_pair_input.write_text(data)
        raise SystemExit
    with TemporaryDirectory() as tmp:
        executable = Path(tmp) / 'pair-search'
        source = Path(__file__).with_name('punctured-pairs.cpp')
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined',
                        '-fno-sanitize-recover=all', source, '-o', executable], check=True)
        for case in CASES:
            print(json.dumps(verify(*case, executable)))
