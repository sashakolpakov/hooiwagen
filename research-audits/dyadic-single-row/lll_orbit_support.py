"""Exact support search and orbit certificate, on the supplied marked Gram.

The subspace solver is exact Gram-LLL plus rational Fincke–Pohst search.
Its general bound is exponential in the square of the subspace dimension.
See LLL_ORBIT_SUPPORT.md for the single-exponential MV alternative.
"""
from itertools import combinations
from operator import index
from pathlib import Path
import sys

from sympy import Matrix, eye, zeros

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "experiments"))
from deterministic_gram_lll import lll_basis
from exact_svp import enumerate_minimum
from polynomial_ritz_word import _positive_definite


def _rows(matrix):
    return [[index(x) for x in row] for row in matrix.tolist()]


def _subspace_shell(gram):
    change = Matrix(lll_basis(_rows(gram)))
    reduced = change.T * gram * change
    h = gram.rows
    # d_i >= 2^{1-i} d_1 in this exact 3/4-LLL basis.
    node_limit = (h + 1) * (2**(h + 1) + 3)**h
    value, small, nodes = enumerate_minimum(
        _rows(reduced), int(reduced[0, 0]), node_limit=node_limit)
    return value, [change * Matrix(x) for x in small], nodes


def orbit_support_certificate(gram, mark, field_degree, free_positions=(), k=1):
    """Search in reduced coordinates, then certify in the original metric.

    free_positions are zero-based indices in the exact 3/4-LLL basis.
    Every support is contained in their union with k other coordinates.
    Use value_certified and complete_shell_certified to interpret the
    candidate and its rotations. On a decline the candidate is still real.
    """
    G, J = Matrix(gram), Matrix(mark)
    size, n, k = G.rows, index(field_degree), index(k)
    if not size or G.cols != size or J.shape != G.shape:
        raise ValueError("supply square Gram and mark matrices of the same positive dimension")
    if any(x.is_Integer is not True for x in list(G) + list(J)):
        raise ValueError("Gram and mark entries must be integers")
    if G != G.T or not _positive_definite(_rows(G)):
        raise ValueError("the Gram must be symmetric positive definite")
    if n < 1 or n & (n - 1) or J**n != -eye(size) or J.T * G * J != G:
        raise ValueError("invalid dyadic degree or marked Gram")
    free = tuple(sorted(set(map(index, free_positions))))
    if any(i < 0 or i >= size for i in free) or not 0 <= k <= size - len(free):
        raise ValueError("invalid free positions or support budget")
    if not free and not k:
        raise ValueError("at least one permitted coordinate is needed")

    chart = Matrix(lll_basis(_rows(G)))
    reduced = chart.T * G * chart
    action = chart.inv() * J * chart
    other = [i for i in range(size) if i not in free]
    numerator = zeros(size)
    power = eye(size)
    for _ in range(n):
        selected = power.extract(other, range(size))
        numerator += selected.T * selected
        power = power * action

    best, shells = None, set()
    tests = nodes = 0
    for outside in combinations(other, k):
        support = tuple(sorted(free + outside))
        cost, words, count = _subspace_shell(reduced.extract(support, support))
        tests += 1
        nodes += count
        if best is None or cost < best:
            best, shells = cost, set()
        if cost == best:
            for word in words:
                lifted = [0] * size
                for j, item in zip(support, word):
                    lifted[j] = int(item)
                shells.add(tuple(lifted))

    inverse = reduced.inv()
    trace = sum((inverse[i, i] for i in other), start=0)

    def gate(cap):
        if k == len(other):
            return True  # Direct enumeration already covered the whole lattice.
        if cap * trace >= (k + 1) * size:
            return False
        return _positive_definite(_rows((k + 1) * n * reduced - cap * numerator))

    value_certified, full = gate(best - 1), gate(best)
    rotations = set()
    for word in shells:
        vector = Matrix(word)
        for _ in range(n):
            original = tuple(map(int, chart * vector))
            rotations.add(original)
            rotations.add(tuple(-a for a in original))
            vector = action * vector
    assert all((Matrix(x).T * G * Matrix(x))[0] == best for x in rotations)
    return {
        "candidate_energy": best, "word": min(rotations),
        "value_certified": value_certified, "complete_shell_certified": full,
        "rotated_words": sorted(rotations), "restricted_tests": tests,
        "enumeration_nodes": nodes, "trace": trace, "free_positions": free, "k": k,
    }


if __name__ == "__main__":
    n = 8
    mark = zeros(n)
    for j in range(n - 1):
        mark[j + 1, j] = 1
    mark[0, n - 1] = -1
    fixtures = [
        ("cube, one free coordinate", eye(n), (0,), 0, 1, True, True),
        ("unary band, singles", 3*eye(n)-mark-mark.T, (), 1, 3, True, False),
        ("unary band, pairs", 3*eye(n)-mark-mark.T, (), 2, 3, True, True),
    ]
    for label, gram, free, k, energy, value, complete in fixtures:
        result = orbit_support_certificate(gram, mark, n, free, k)
        assert (result["candidate_energy"], result["value_certified"],
                result["complete_shell_certified"]) == (energy, value, complete)
        assert len(result["rotated_words"]) == 2*n
        print(label, "minimum", energy, "full", complete, "subspaces", result["restricted_tests"],
              "nodes", result["enumeration_nodes"], "trace", result["trace"])

    if "--nonaxis" in sys.argv[1:]:
        # Published degree-16 control, with the first half as free coordinates.
        coeffs = [100, 4, -42, 20, 15, -23, 19, 40, 0, -40, -19, 23, -15, -20, 42, -4]
        gram = Matrix(16, 16, lambda i, j: coeffs[abs(i-j)])
        mark = zeros(16)
        for j in range(15):
            mark[j + 1, j] = 1
        mark[0, 15] = -1
        for free, k, energy, proved in [((), 1, 100, False), (range(8), 4, 90, True)]:
            result = orbit_support_certificate(gram, mark, 16, free, k)
            assert result["candidate_energy"] == energy
            assert result["value_certified"] == result["complete_shell_certified"] == proved
            assert len(result["rotated_words"]) == 32
            print("degree-16 control", "candidate", energy, "certified", proved,
                  "subspaces", result["restricted_tests"], "nodes", result["enumeration_nodes"])
