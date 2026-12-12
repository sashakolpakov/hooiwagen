"""Exact finite-index SVP replay for graph incidence kernels. Requires NetworkX."""
from collections import deque
from fractions import Fraction
from itertools import product
from math import isqrt, lcm

import networkx as nx


class Flows:
    def __init__(self, edges, weights, moduli, labels):
        self.edges = tuple(edges)
        self.vertices = sorted({v for edge in edges for v in edge})
        fractions = list(map(Fraction, weights))
        self.scale = lcm(*(w.denominator for w in fractions))
        self.weights = tuple(int(w * self.scale) for w in fractions)
        self.moduli, self.labels = moduli, labels
        assert len(edges) == len(weights) == len(labels) and min(self.weights) > 0
        assert all(len(row) == len(moduli) for row in labels)

    def energy(self, x):
        return sum(w * v * v for w, v in zip(self.weights, x))

    def original(self, x):
        return all(sum(v * row[j] for v, row in zip(x, self.labels)) % m == 0
                   for j, m in enumerate(self.moduli))

    def minimum_extension(self, pins):
        graph = nx.MultiDiGraph()
        demand = dict.fromkeys(self.vertices, 0)
        graph.add_nodes_from(self.vertices)
        fixed_cost = 0
        for i, ((u, v), w) in enumerate(zip(self.edges, self.weights)):
            if i in pins:
                x = pins[i]
                fixed_cost += w * abs(x)
                demand[u] += x
                demand[v] -= x
            else:
                graph.add_edge(u, v, capacity=1, weight=w)
                graph.add_edge(v, u, capacity=1, weight=w)
        nx.set_node_attributes(graph, demand, 'demand')
        try:
            return fixed_cost + nx.network_simplex(graph)[0]
        except nx.NetworkXUnfeasible:
            return None

    def ternary(self, cap):
        def descend(prefix):
            cost = self.minimum_extension(dict(enumerate(prefix)))
            if cost is None or cost > cap:
                return
            if len(prefix) == len(self.edges):
                yield prefix
            else:
                for sign in (-1, 0, 1):
                    yield from descend(prefix + (sign,))
        return [x for x in descend(()) if any(x)]


def solve(flow):
    costs = (flow.minimum_extension({i: 1}) for i in range(len(flow.edges)))
    cap = min(v for v in costs if v is not None)  # Sign symmetry covers -1.
    rounds = 0
    while True:
        rounds += 1
        steps = flow.ternary(cap)
        zero = (0,) * len(flow.edges)
        seen, queue = {zero}, deque([zero])
        while queue:
            x = queue.popleft()
            for step in steps:
                y = tuple(v + s for v, s in zip(x, step))
                if y not in seen and flow.energy(y) <= cap:
                    seen.add(y)
                    queue.append(y)
        hits = {x for x in seen if any(x) and flow.original(x)}
        if hits:
            best = min(map(flow.energy, hits))
            return best, {x for x in hits if flow.energy(x) == best}, rounds
        cap *= 2


def cycle_oracle(flow, cap):
    tree = nx.Graph()
    components = nx.utils.UnionFind(flow.vertices)
    chords = []
    for i, (u, v) in enumerate(flow.edges):
        if components[u] == components[v]:
            chords.append(i)
        else:
            components.union(u, v)
            tree.add_edge(u, v, index=i)
    basis = []
    for i in chords:
        cycle = [0] * len(flow.edges)
        cycle[i] = 1
        u, v = flow.edges[i]
        path = nx.shortest_path(tree, v, u)
        for a, b in zip(path, path[1:]):
            j = tree[a][b]['index']
            cycle[j] = 1 if flow.edges[j] == (a, b) else -1
        basis.append(cycle)

    bounds = [isqrt(cap // flow.weights[i]) for i in chords]
    best, minimizers = cap + 1, set()
    for coeff in product(*(range(-t, t + 1) for t in bounds)):
        x = tuple(sum(v * q for v, q in zip(coeff, col)) for col in zip(*basis))
        energy = flow.energy(x)
        if any(x) and energy <= min(cap, best) and flow.original(x):
            if energy < best:
                best, minimizers = energy, set()
            minimizers.add(x)
    return best, minimizers


def main():
    edges = [(u, v) for u in range(3) for v in range(3, 6)]
    bipartite = Flows(edges, ['3/2', 1, '5/4', '3/2', 1, 2, 2, '5/4', 1],
                      (5,), [(j,) for j in (1, 0, 2, 0, 1, 0, 3, 2, 4)])
    bowtie = Flows([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)],
                   [1, 1, '3/2', 1, '5/4', 2], (4, 6),
                   [(0, 0), (0, 0), (1, 1), (0, 0), (0, 0), (1, -1)])
    results = []
    for name, flow in [('K3,3', bipartite), ('two-label', bowtie)]:
        best, words, rounds = solve(flow)
        assert (best, words) == cycle_oracle(flow, best)
        expected = Fraction(9, 2) if name == 'K3,3' else Fraction(31)
        assert Fraction(best, flow.scale) == expected and len(words) == 2
        if name == 'two-label':
            assert rounds > 1 and all(max(map(abs, x)) == 2 for x in words)
        results.append(f'{name} minimum {Fraction(best, flow.scale)}, '
                       f'{len(words)} minimizers, budgets tried {rounds}')
    print('PASS | ' + ' | '.join(results))


if __name__ == '__main__':
    main()
