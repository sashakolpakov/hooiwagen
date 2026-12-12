"""Compare exact physical graph cuts with complete box enumeration, degree eight."""
from itertools import combinations, islice, product
from math import isqrt, prod

import networkx as nx
import numpy as np
import sympy as sp


def switching(gram, pins):
    signs = {}
    free = sorted(set(range(gram.rows)) - set(pins))
    for root in free:
        if root in signs:
            continue
        signs[root] = 1
        pending = [root]
        while pending:
            i = pending.pop()
            for j in free:
                if i == j or gram[i, j] == 0:
                    continue
                required = signs[i] * (1 if gram[i, j] < 0 else -1)
                if j in signs:
                    if signs[j] != required:
                        return None
                else:
                    signs[j] = required
                    pending.append(j)
    return signs


def solve_box(gram, pinned, signs, limits):
    return solve_labels(gram, pinned, signs, {i: list(range(lo, hi + 1))
                        for i, (lo, hi) in limits.items()})


def solve_labels(gram, pinned, signs, labels):
    # Capacities here encode Q exactly, since its binary cross coefficient is 2*Qij.
    nodes = {i: [(i, t) for t in values[1:]] for i, values in labels.items()}
    base = sp.Matrix([pinned[i] if i in pinned else signs[i] * labels[i][0]
                      for i in range(gram.rows)])
    linear = {}
    step = {}
    for i, chain in nodes.items():
        start = labels[i][0]
        for previous, node in zip(labels[i], chain):
            t = node[1]
            step[node] = t - previous
            linear[node] = int(2 * signs[i] * (gram.row(i) * base)[0] * step[node]
                               + gram[i, i] * ((t - start)**2 - (previous - start)**2))
    graph = nx.DiGraph()
    graph.add_nodes_from(["source", "sink", *linear])
    for i, j in combinations(nodes, 2):
        cap = -int(signs[i] * signs[j] * gram[i, j])
        assert cap >= 0
        if cap:
            for a, b in product(nodes[i], nodes[j]):
                weight = cap * step[a] * step[b]
                graph.add_edge(a, b, capacity=weight)
                graph.add_edge(b, a, capacity=weight)
                linear[a] -= weight
                linear[b] -= weight
    constant = int((base.T * gram * base)[0])
    for node, coeff in linear.items():
        if coeff < 0:
            graph.add_edge("source", node, capacity=-coeff)
            constant += coeff
        elif coeff > 0:
            graph.add_edge(node, "sink", capacity=coeff)
    infinity = 1 + sum(data["capacity"] for _, _, data in graph.edges(data=True))
    for chain in nodes.values():
        for earlier, later in zip(chain, chain[1:]):
            graph.add_edge(later, earlier, capacity=infinity)
    cost, (ones, _) = nx.minimum_cut(graph, "source", "sink")
    word = list(base)
    for i, chain in nodes.items():
        word[i] += signs[i] * sum(step[node] for node in chain if node in ones)
    word = sp.Matrix(word)
    physical = int((word.T * gram * word)[0])
    assert physical == cost + constant and any(word)
    return physical, tuple(map(int, word))


def main():
    n = 8
    shift = sp.zeros(n)
    for j in range(n - 1):
        shift[j + 1, j] = 1
    shift[0, n - 1] = -1
    delta = 2 * sp.eye(n) - shift - shift.T
    gram = 56 * delta - sp.eye(n) + shift**3 + (shift.T)**3
    assert gram.is_positive_definite and shift.T * gram * shift == gram
    incumbent = min(gram.diagonal())
    widths = [isqrt(int(value)) for value in (incumbent * gram.inv()).diagonal()]
    trials = 0
    for k in range(n + 1):
        for pins in combinations(range(n), k):
            trials += 1
            signs = switching(gram, pins)
            if signs is not None:
                break
        if signs is not None:
            break
    limits = {i: (-widths[i], widths[i]) for i in signs}
    cuts = 0
    best = (int(incumbent), tuple([1] + [0] * (n - 1)))
    for values in product(*(range(-widths[i], widths[i] + 1) for i in pins)):
        branches = [limits] if any(values) else [
            {**limits, i: restricted} for i in limits
            for restricted in [(-widths[i], -1), (1, widths[i])]]
        for branch in branches:
            best = min(best, solve_box(gram, dict(zip(pins, values)), signs, branch))
            cuts += 1
    array = np.array(gram, dtype=np.int64)
    grid = product(*(range(-w, w + 1) for w in widths))
    # Independently evaluate every tuple, with an explicit overflow bound.
    assert sum(abs(int(gram[i, j])) * widths[i] * widths[j]
               for i in range(n) for j in range(n)) < 2**62
    reference = int(incumbent)
    ties = examined = 0
    while batch := list(islice(grid, 32768)):
        words = np.asarray(batch, dtype=np.int64)
        energies = ((words @ array) * words).sum(axis=1)
        positive = energies[energies != 0]
        low = int(positive.min())
        if low < reference:
            reference, ties = low, 0
        if low == reference:
            ties += int(np.count_nonzero(positive == low))
        examined += len(batch)
    assert examined == prod(2 * w + 1 for w in widths)
    assert reference == best[0] < incumbent
    print(f"degree {n}, axis incumbent {incumbent}, radii {widths}")
    print(f"tested pin sets {trials}, first passing set {pins}, exact cuts {cuts}")
    print(f"physical minimum {best[0]}, returned word {best[1]}")
    print(f"exhaustive words including zero {examined}, signed minimum ties {ties}")


if __name__ == "__main__":
    main()
