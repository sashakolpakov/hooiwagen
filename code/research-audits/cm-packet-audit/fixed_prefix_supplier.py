"""Exact small certificates for FIXED_PREFIX_SUPPLIER_LIMIT.md, Python 3."""

from itertools import product
from math import isqrt
import json


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def apply(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def multiply(left, right):
    return transpose([apply(left, column) for column in transpose(right)])


def minor(matrix, row, col):
    return [[x for j, x in enumerate(v) if j != col]
            for i, v in enumerate(matrix) if i != row]


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * x * determinant(minor(matrix, 0, j))
               for j, x in enumerate(matrix[0]))


def adjugate(matrix):
    return [[(-1)**(i+j) * determinant(minor(matrix, j, i))
             for j in range(len(matrix))] for i in range(len(matrix))]


def energy(gram, word):
    return sum(a*b for a, b in zip(word, apply(gram, word)))


def negacyclic_shift(size):
    matrix = [[0]*size for _ in range(size)]
    matrix[0][-1] = -1
    for i in range(1, size):
        matrix[i][i-1] = 1
    return matrix


def pair_change(size, bound, cutoff):
    m = bound + cutoff + 1
    change = identity(size)
    for i in range(0, size, 2):
        change[i][i:i+2] = [-m, -(m*m+1)]
        change[i+1][i:i+2] = [m+1, m*(m+1)+1]
    return change


def dense_change(size, bound, cutoff):
    m = bound + 2
    p = bound + cutoff + 1
    change = identity(size)
    change[0] = [m**i for i in range(size)]
    for i in range(1, size):
        change[i] = [a + p*b for a, b in zip(change[i], change[0])]
    change[0] = [a+b for a, b in zip(change[0], change[1])]
    return change


def check_case(gram, marking, cap, cutoff):
    size = len(gram)
    adj = adjugate(gram)
    bound = isqrt(cap * max(adj[i][i] for i in range(size)) // determinant(gram))
    words = [x for x in product(range(-bound, bound+1), repeat=size)
             if 0 < energy(gram, x) <= cap]
    assert {x for x in words} == {
        tuple(sign*a for a in e) for e in identity(size) for sign in (-1, 1)
    }
    assert {energy(gram, x) for x in words} == {cap}
    results = {}
    for name, build in [('adjacent_pairs', pair_change), ('dense', dense_change)]:
        change = build(size, bound, cutoff)
        assert determinant(change) == 1
        basis = adjugate(change)
        assert multiply(change, basis) == identity(size)
        written_gram = multiply(transpose(basis), multiply(gram, basis))
        written_mark = multiply(change, multiply(marking, basis))
        assert multiply(transpose(written_mark), multiply(written_gram, written_mark)) == written_gram
        for word in words:
            coordinates = apply(change, word)
            assert apply(basis, coordinates) == list(word)
            assert energy(written_gram, coordinates) == energy(gram, word)
            assert all(abs(v) > cutoff for v in coordinates if v)
            if name == 'dense':
                assert all(abs(v) > cutoff for v in coordinates)
        results[name] = [apply(change, e) for e in identity(size)]
    return {'cap': cap, 'K': cutoff, 'H': bound, 'signed_ball_count': len(words),
            'new_coordinates_of_positive_axes': results}


if __name__ == '__main__':
    j = negacyclic_shift(4)
    g = [[6*int(i == k) + j[i][k] + j[k][i] for k in range(4)] for i in range(4)]
    print(json.dumps({'cube2': check_case(identity(2), negacyclic_shift(2), 1, 1),
                      'dyadic4': check_case(g, j, 6, 2)}, indent=2))
