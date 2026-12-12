"""Exact centered orbit-norm certificate kernel; no shortest-vector calls."""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
import time
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Mat


def write_json(path, data):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
    os.replace(tmp, path)


def eye(n):
    return Mat([[int(i == j) for j in range(n)] for i in range(n)])


def power(a, k):
    out = eye(a.nrows())
    while k:
        if k & 1:
            out = out * a
        a = a * a
        k //= 2
    return out


def multiplication(a):
    n = len(a)
    return Mat([[a[i-j] if i >= j else -a[n+i-j]
                 for j in range(n)] for i in range(n)])


def mul(a, b):
    n = len(a)
    out = [Q(0) for _ in range(n)]
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            k = i+j
            out[k % n] += ai*bj if k < n else -ai*bj
    return out


def conj(a):
    return [a[0]] + [-a[-i] for i in range(1, len(a))]


def pd_check(matrix):
    """Exact LDL, returning a rational nonpositive direction on failure."""
    n = len(matrix)
    a = [[Q(v) for v in row] for row in matrix]
    original = [[Q(v) for v in row] for row in matrix]
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(n))
    lower = [[Q(int(i == j)) for j in range(n)] for i in range(n)]
    diagonal = []
    for j in range(n):
        pivot = a[j][j]
        if pivot <= 0:
            v = [Q(0) for _ in range(n)]
            v[j] = Q(1)
            for i in range(j-1, -1, -1):
                v[i] = -sum((lower[k][i]*v[k] for k in range(i+1, j+1)), Q(0))
            value = sum((v[i]*original[i][k]*v[k]
                         for i in range(n) for k in range(n)), Q(0))
            assert value == pivot and value <= 0
            return {'positive_definite': False, 'pivot_index': j,
                    'pivot': str(pivot), 'direction': list(map(str, v)),
                    'direction_value': str(value)}
        diagonal.append(pivot)
        for i in range(j+1, n):
            lower[i][j] = a[i][j]/pivot
        for i in range(j+1, n):
            for k in range(j+1, i+1):
                a[i][k] -= lower[i][j]*pivot*lower[k][j]
                a[k][i] = a[i][k]
    determinant = math.prod(diagonal)
    trace = sum((original[i][i] for i in range(n)), Q(0))
    return {'positive_definite': True, 'ldl_diagonal': list(map(str, diagonal)),
            'ldl_lower': [[str(v) for v in row] for row in lower],
            'determinant': str(determinant), 'trace': str(trace)}


def prepare(fixture_path, output):
    start = time.monotonic()
    source = Path(fixture_path).read_bytes()
    fixture = json.loads(source)
    n = fixture['degree']
    assert n >= 2 and n & (n-1) == 0
    g, j = Mat(fixture['gram']), Mat(fixture['action'])
    assert g.nrows() == n == g.ncols() == j.nrows() == j.ncols()
    assert g == g.transpose()
    assert all(g[a,b].q == 1 and j[a,b].q == 1 for a in range(n) for b in range(n))
    validation = pd_check([[g[a,b] for b in range(n)] for a in range(n)])
    assert validation['positive_definite']
    assert j.transpose()*g*j == g and power(j, n) == -eye(n)
    columns = []
    v = Mat([[int(i == 0)] for i in range(n)])
    for _ in range(n):
        columns.append([v[i,0] for i in range(n)])
        v = j*v
    chart = Mat([[columns[k][i] for k in range(n)] for i in range(n)])
    d0, determinant = chart.det(), g.det()
    assert d0 and determinant > 0
    h = chart.transpose()*g*chart
    alpha = [h[0,i] for i in range(n)]
    assert alpha == conj(alpha) and multiplication(alpha) == h
    norm_alpha = multiplication(alpha).det()
    assert norm_alpha == d0*d0*determinant
    pi = [Q(0) for _ in range(n)]
    pi[0], pi[1] = Q(1), Q(-1)
    base = [a/(2*n) for a in mul(alpha, mul(pi, conj(pi)))]
    value = base[:]
    coefficients = []
    result = {'status': 'preparing', 'input_sha256': hashlib.sha256(source).hexdigest(),
              'n': n, 'anchor': 'e0', 'anchor_energy': str(g[0,0]),
              'chart_determinant': str(d0), 'gram_determinant': str(determinant),
              'alpha': list(map(str, alpha)), 'norm_alpha': str(norm_alpha),
              'coefficients': coefficients, 'completed_profiles': 0}
    write_json(output, result)
    for offset in range(2*n):
        characteristic = multiplication(value).charpoly()
        row = [(-1)**k * characteristic[n-k] for k in range(n+1)]
        assert row[0] == 1
        assert row[n] == 4*norm_alpha/Q((2*n)**n)
        coefficients.append(list(map(str, row)))
        result['completed_profiles'] = offset+1
        result['elapsed_seconds'] = time.monotonic()-start
        write_json(output, result)
        value = value[1:] + [-value[0]]
    assert value == base
    for offset in range(2*n):
        assert coefficients[offset] == coefficients[(-offset) % (2*n)]
    result['status'] = 'complete'
    result['maximum_coefficient_bits'] = max(
        max(abs(Q(v).p).bit_length(), Q(v).q.bit_length())
        for row in coefficients for v in row)
    result['elapsed_seconds'] = time.monotonic()-start
    write_json(output, result)
    return result
