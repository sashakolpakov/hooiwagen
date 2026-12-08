"""Exhaustive small algebra check. No shortest-vector or asymptotic test."""
from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
import json
from sympy import Matrix, Rational, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form as hnf


def multiply(a, b):
    n = len(a)
    result = zeros(n, 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            result[(i + j) % n] += (-1 if i + j >= n else 1) * v * w
    return result


def conjugate(a):
    return Matrix([a[0], *[-v for v in reversed(list(a)[1:])]])


def check(n, numerator, denominator):
    d = n // 2
    one = eye(n)[:, 0]
    x = eye(n)[:, 1]
    pi = one - x
    delta = multiply(pi, conjugate(pi))
    y = x + conjugate(x)
    powers = [one]
    for i in range(1, d):
        powers.append(multiply(y, powers[-1]))
    embed = Matrix.hstack(*powers)
    inverse = embed[:d, :].inv()

    def coord(a):
        b = inverse * a[:d, :]
        assert embed * b == a and all(t.is_Integer for t in b)
        return b

    def mult_matrix(a):
        return Matrix.hstack(*(coord(multiply(a, u)) for u in powers))

    transport = 4 * mult_matrix(delta).inv()
    pattern_counts = Counter()
    gain_count = 0
    nontrivial = 0
    for bits in product((0, 1), repeat=n):
        b = Matrix(bits)
        f = denominator * b - numerator * Matrix.ones(n, 1)
        z = multiply(pi, f) / 2
        assert z == -numerator * one + (denominator // 2) * multiply(pi, b)
        hz = multiply(z, conjugate(z))
        h = multiply(f, conjugate(f))
        assert 4 * hz == multiply(delta, h)
        c = reduce(gcd, map(int, hz))
        assert c > 0 and c % 2 == 1
        g = coord(hz / c)
        pattern_counts[tuple(int(v) % 2 for v in g)] += 1
        if denominator == 2:
            continue

        assert all((v - w) % 2 == 0 for v, w in zip(z, one))
        assert all((v - w) % 2 == 0 for v, w in zip(g, eye(d)[:, 0]))
        basis = hnf(mult_matrix(hz / c))
        assert int(basis.det()) % 2 == 1
        # Choose the residue lift from an ideal basis, without using its generator.
        unit = eye(d)[:, 0]
        coeff = basis.inv_mod(2) * unit
        r = basis * coeff
        assert all((v - w) % 2 == 0 for v, w in zip(r, unit))
        old_basis = transport * basis
        old_target = coord(h) / c
        assert transport * g == old_target
        test = (2 * old_basis).inv() * (old_target - transport * r)
        assert all(v.is_Integer for v in test)
        assert abs((2 * old_basis).det() / old_basis.det()) == 2**d
        nontrivial += int(r != g)
        gain_count += 1
    if denominator == 2:
        # Delta has real-field coordinates 2-Y, so delta^2 S mod 2 = Y^2 S.
        assert all(a[:2] == (1, 0) for a in pattern_counts)
        assert len(pattern_counts) == 2**(d - 2)
        assert len(set(pattern_counts.values())) == 1
    return dict(n=n, numerator=numerator, denominator=denominator, masks=2**n,
                residue_count=len(pattern_counts), counts=sorted(set(pattern_counts.values())),
                transported_gates_checked=gain_count, representative_differs_from_generator=nontrivial)


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    proto = json.loads((here / 'protocol.json').read_text())
    assert sha256(Path(__file__).read_bytes()).hexdigest() == proto['source_sha256']
    out = [check(*case) for case in proto['cases']]
    print(json.dumps({'rows': out, 'assertion_failures': 0}, indent=2))
