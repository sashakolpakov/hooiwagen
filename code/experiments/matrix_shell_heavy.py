"""Exact matrix-heavy keys on a product tree for a small packed graph chart."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import prod

from packed_graph_moments import PackedGraph, power_sums


def feature(key):
    energy, residual = key
    return 1, energy, residual


def key_sum(left, right):
    return left[0] + right[0], left[1] + right[1]


def gram(records):
    """An independent check and the single-coordinate moment evaluator."""
    result = [[0] * 3 for _ in range(3)]
    for key, count in records:
        phi = feature(key)
        for i in range(3):
            for j in range(3):
                result[i][j] += count * phi[i] * phi[j]
    return result


EMBED = (((0, 0),), ((1, 0), (0, 1)), ((2, 0), (0, 2)))


def contract(left, right):
    return [[sum(left[i][k] * right[j][l]
                 for i, j in ip for k, l in jp)
             for jp in EMBED] for ip in EMBED]


def psd(matrix):
    """All principal minors, including singular 3D cases."""
    a, b, c = matrix[0]
    _, d, e = matrix[1]
    _, _, f = matrix[2]
    return (min(a, d, f) >= 0 and a*d >= b*b and a*f >= c*c and d*f >= e*e
            and a*d*f + 2*b*c*e >= a*e*e + d*c*c + f*b*b)


def dominated(total, key, count, numerator, denominator):
    phi = feature(key)
    return psd([[numerator * total[i][j] - denominator * count * phi[i] * phi[j]
                 for j in range(3)] for i in range(3)])


@dataclass
class Node:
    start: int
    stop: int
    count: int
    total: list
    records: dict


def reduce_graph(graph, eps_den):
    nodes = []

    def build(start, stop):
        if stop == start + 1:
            low, high = graph.box[start]
            raw = {}
            for digit in range(low, high + 1):
                key = (int(start < graph.physical) * digit**2, graph.coefficients[start]*digit)
                count, witness = raw.get(key, (0, (digit,)))
                raw[key] = (count + 1, witness)
            total = gram((key, v[0]) for key, v in raw.items())
            node_count = 1
        else:
            mid = stop - 1 if stop - start > 3 else (start + stop) // 2
            left = build(start, mid)
            right = build(mid, stop)
            total = contract(left.total, right.total)
            node_count = 1 + left.count + right.count
            raw = {}
            for lkey, (nleft, lword) in left.records.items():
                for rkey, (nright, rword) in right.records.items():
                    key = key_sum(lkey, rkey)
                    count, witness = raw.get(key, (0, lword + rword))
                    raw[key] = count + nleft * nright, witness
        records = {k: v for k, v in raw.items() if not dominated(total, k, v[0], 1, eps_den)}
        node = Node(start, stop, node_count, total, records)
        nodes.append(node)
        return node

    return build(0, len(graph.box)), nodes


def first_shell(records, cap):
    energies = [energy for energy, residue in records if residue == 0 and 0 < energy <= cap]
    if not energies:
        return None, 0
    first = min(energies)
    return first, records[(first, 0)][0]


def audit(graph, root, nodes, eps_den):
    stats = []
    for node in nodes:
        original = {}
        indices = range(node.start, node.stop)
        intervals = [range(graph.box[i][0], graph.box[i][1] + 1) for i in indices]
        for word in product(*intervals):
            key = (sum(x*x for i, x in zip(indices, word) if i < graph.physical),
                   sum(graph.coefficients[i]*x for i, x in zip(indices, word)))
            original[key] = original.get(key, 0) + 1
        assert node.total == gram(original.items())
        assert node.records.keys() <= original.keys()
        partial = heavy = 0
        for key, exact_count in original.items():
            kept_count, witness = node.records.get(key, (0, ()))
            if kept_count:
                actual_key = (sum(x*x for i, x in zip(indices, witness) if i < graph.physical),
                              sum(graph.coefficients[i]*x for i, x in zip(indices, witness)))
                assert actual_key == key and len(witness) == len(indices)
            assert 0 <= kept_count <= exact_count
            partial += 0 < kept_count < exact_count
            assert dominated(node.total, key, exact_count - kept_count, node.count, eps_den)
            if not dominated(node.total, key, exact_count, node.count, eps_den):
                heavy += 1
                assert kept_count
        stats.append((len(original), len(node.records), partial, heavy))
        if node is root:
            truth = {key: (n, None) for key, n in original.items()}
    return stats, first_shell(truth, graph.threshold)


def determinant(matrix):
    a, b, c = matrix[0]
    _, d, e = matrix[1]
    _, _, f = matrix[2]
    return a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b


def root_leverage(root, key):
    count = root.records[key][0]
    phi = feature(key)
    residual = [[root.total[i][j] - count*phi[i]*phi[j] for j in range(3)] for i in range(3)]
    return 1 - Fraction(determinant(residual), determinant(root.total))


def huge_leaf():
    lo, hi = -(2**70), 2**70
    eps_den = 32

    def interval_gram(low, high):
        moments = power_sums(low, high, 4)
        powers = (0, 2, 1)
        return [[moments[i+j] for j in powers] for i in powers]

    total = interval_gram(lo, hi)
    stack = [(lo, hi)]
    candidates = []
    visits = 0
    while stack:
        low, high = stack.pop()
        visits += 1
        local = interval_gram(low, high)
        # A count of at most two preimages allows half the per-key tolerance.
        if psd([[total[i][j] - 2*eps_den*local[i][j]
                 for j in range(3)] for i in range(3)]):
            continue
        if low == high:
            candidates.append(low)
        else:
            mid = (low + high) // 2
            stack.extend(((low, mid), (mid + 1, high)))
    assert not candidates
    print(f"unary 2^71+1 points, tolerance 1/{eps_den}, "
          f"{visits} interval moment queries, zero heavy keys")


def run(name, graph, eps_den):
    root, nodes = reduce_graph(graph, eps_den)
    stats, exact_first = audit(graph, root, nodes, eps_den)
    selected_first = first_shell(root.records, graph.threshold)
    print(f"{name}: intervals={graph.box}, trials={prod(high-low+1 for low, high in graph.box)}, "
          f"epsilon=1/{eps_den}, root full/retained keys={stats[-1][:2]}")
    print(f"  nonroot full-minus-retained keys={sum(a-b for a,b,_,_ in stats[:-1])}, "
          f"partial root keys={stats[-1][2]}, root guaranteed-heavy keys={stats[-1][3]}")
    assert selected_first == exact_first
    print(f"  chart minimum and multiplicity={selected_first}")
    key = (selected_first[0], 0)
    word = root.records[key][1]
    energy, packed, vector = graph.point(word)
    assert energy == selected_first[0] and packed == 0 and not any(vector)
    probability = Fraction(root.records[key][0], root.total[0][0])
    leverage = root_leverage(root, key)
    print(f"  witness x={word[:graph.n]}, e={word[graph.n:graph.physical]}, "
          f"wraps={word[graph.physical:]}, counting mass={probability}, "
          f"max filtered retained mass={leverage}")
    return stats, probability, leverage


if __name__ == '__main__':
    # Quartic native P=(17,X-2), e is the constant coefficient and x
    # holds coefficients of X through X^3. A signed rotation puts a
    # nonzero shortest coefficient on X with positive sign.
    native = PackedGraph(((-2, -4, -8),), 17, 5, ((1, 2), (-2, 2), (-2, 2)), ((-2, 2),))
    stats, uniform, filtered = run("native quartic p=17", native, 200)
    assert uniform < Fraction(1, 200) < filtered
    assert stats[-1][1] < stats[-1][0] and any(a != b for a,b,_,_ in stats[:-1])
    # Duplicate rows on separate physical error coordinates permit
    # an explicit key with a strictly underestimated retained count.
    physical = PackedGraph(((1, 1), (1, 1)), 7, 9, ((1, 3), (-3, 3)), ((-3, 3), (-3, 3)))
    stats, _, _ = run("systematic two-error chart", physical, 750)
    assert stats[-1][2] > 0
    # A correlated binary graph has keys covered by the cumulative theorem
    # while other keys lose trials at internal merges.
    dimension = 13
    binary = PackedGraph(((1,)*dimension,), 31, 2,
                         ((1, 1),) + ((0, 1),)*(dimension-1), ((0, 1),))
    root, nodes = reduce_graph(binary, 150)
    stats, exact_first = audit(binary, root, nodes, 150)
    assert stats[-1] == (26, 22, 4, 10) and root.count == 29
    assert first_shell(root.records, 2) == (None, 0) and exact_first == (2, 1)
    print("binary sum graph: 10 keys above cumulative margin 29/150 all retained; "
          "4 of 22 retained keys lose trials; the light energy-two key is pruned")
    huge_leaf()
