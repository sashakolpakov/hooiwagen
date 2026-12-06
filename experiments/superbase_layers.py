#!/usr/bin/env python3
"""Exact near-minimum-cut SVP in a finite-index sublattice of a first-kind ambient.

Requires NetworkX. All capacities are integers after one common rational scaling.
Run with python3 experiments/superbase_layers.py.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, lcm

import networkx as nx


@dataclass
class Instance:
    name: str
    vertices: int
    edges: tuple
    denominator: int
    moduli: tuple
    labels: tuple

    @classmethod
    def make(cls, name, edges, moduli, free_labels):
        # Vertex zero is the negative sum of the remaining superbase vectors.
        n = 1 + len(free_labels)
        edges = [(i, j, Fraction(w)) for i, j, w in edges]
        scale = lcm(*(w.denominator for _, _, w in edges))
        weights = tuple((i, j, int(w * scale)) for i, j, w in edges)
        if any(not (0 <= i < j < n and w > 0) for i, j, w in weights):
            raise ValueError("Use positive edges in increasing endpoint order.")
        if len({(i, j) for i, j, _ in weights}) != len(weights):
            raise ValueError("Combine parallel edges before calling.")
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from((i, j) for i, j, _ in weights)
        if n < 2 or not nx.is_connected(G):
            raise ValueError("The conorm graph must be connected.")
        if any(m < 2 for m in moduli) or any(len(y) != len(moduli) for y in free_labels):
            raise ValueError("Invalid quotient presentation.")
        first = tuple(-sum(y[k] for y in free_labels) % m for k, m in enumerate(moduli))
        return cls(name, n, weights, scale, tuple(moduli), (first, *free_labels))

    def energy(self, z):
        return sum(w * (z[i] - z[j]) ** 2 for i, j, w in self.edges)

    def syndrome(self, z):
        return tuple(sum(z[i] * self.labels[i][k] for i in range(self.vertices)) % m
                     for k, m in enumerate(self.moduli))


def minimum_extension(graph, inside, outside):
    """Minimum cut containing all inside vertices and excluding all outside."""
    contracted = nx.Graph()
    contracted.add_nodes_from((-1, -2))

    def vertex(i):
        if inside >> i & 1:
            return -1
        if outside >> i & 1:
            return -2
        return i
    for i, j, w in graph.edges:
        a, b = vertex(i), vertex(j)
        if a == b:
            continue
        if contracted.has_edge(a, b):
            contracted[a][b]["capacity"] += w
        else:
            contracted.add_edge(a, b, capacity=w)
    return nx.minimum_cut_value(contracted, -1, -2, flow_func=nx.algorithms.flow.edmonds_karp)


def budgeted_cuts(graph, cap):
    """List all oriented nontrivial cuts of capacity at most cap."""
    n = graph.vertices
    full = (1 << n) - 1
    found = {}
    tests = 0

    # Vertex zero is outside. The first vertex on the inside is unique.
    stack = [(i + 1, 1 << i, (1 << i) - 1) for i in range(1, n)]
    while stack:
        i, inside, outside = stack.pop()
        tests += 1
        lower = minimum_extension(graph, inside, outside)
        if lower > cap:
            continue
        if i == n:
            found[inside] = found[full ^ inside] = lower
        else:
            stack.append((i + 1, inside | (1 << i), outside))
            stack.append((i + 1, inside, outside | (1 << i)))
    return found, tests


def level_words(graph, cap, stats=None):
    """Yield each (root-pinned potential, scaled energy) in the closed ball once."""
    if cap < 0:
        raise ValueError("The energy cap must be nonnegative.")
    cuts, tests = budgeted_cuts(graph, cap)
    n = graph.vertices
    levels = [(mask, cost, tuple((mask >> i) & 1 for i in range(n)))
              for mask, cost in cuts.items()]
    if stats is not None:
        stats.update(cuts=len(cuts), tests=tests, expanded=0)
    stack = [((1 << n) - 1, (0,) * n, 0)]
    while stack:
        previous, z, energy = stack.pop()
        yield tuple(v - z[0] for v in z), energy
        if energy == cap:
            continue
        if stats is not None:
            stats["expanded"] += 1
        for mask, price, level in levels:
            if mask & ~previous or energy + price > cap:
                continue
            nxt = tuple(a + b for a, b in zip(z, level))
            q = graph.energy(nxt)
            assert q >= energy + price
            if q <= cap:
                stack.append((mask, nxt, q))


def bounded_layers(graph, cap):
    stats = {}
    best, winners = cap, set()
    for z, energy in level_words(graph, cap, stats):
        if energy > best or not any(z) or any(graph.syndrome(z)):
            continue
        if energy < best:
            best = energy
            winners.clear()
        winners.add(z)
    return winners, best, (cap, stats["cuts"], stats["tests"], stats["expanded"])


def solve(graph):
    lam = min(minimum_extension(graph, 1, 1 << i) for i in range(1, graph.vertices))
    cap = lam
    stats = []
    while True:
        winners, best, counts = bounded_layers(graph, cap)
        stats.append(counts)
        if winners:
            assert all(graph.energy(z) == best and not any(graph.syndrome(z)) for z in winners)
            return lam, best, winners, stats
        cap *= 2


def exhaustive_tree(graph, cap):
    """Independent enumeration of integer edge differences on one spanning tree."""
    adjacency = [[] for _ in range(graph.vertices)]
    for i, j, w in graph.edges:
        adjacency[i].append((j, w))
        adjacency[j].append((i, w))
    order = [0]
    seen = {0}
    tree = []
    for i in order:
        for j, w in adjacency[i]:
            if j not in seen:
                seen.add(j)
                order.append(j)
                tree.append((i, j, w))
    z = [0] * graph.vertices
    best = cap
    winners = set()

    def visit(k, cost):
        nonlocal best
        if k == len(tree):
            if not any(z) or any(graph.syndrome(z)):
                return
            q = graph.energy(z)
            if q <= best:
                if q < best:
                    winners.clear()
                winners.add(tuple(z))
                best = q
            return
        i, j, w = tree[k]
        radius = isqrt(max(0, best - cost) // w)
        for diff in range(-radius, radius + 1):
            next_cost = cost + w * diff * diff
            if next_cost <= best:
                z[j] = z[i] + diff
                visit(k + 1, next_cost)

    visit(0, 0)
    return best, winners


def main():
    ordinary = Instance.make("weighted graph", [(0, 1, 2), (0, 2, 3), (1, 2, 1),
                              (1, 3, 4), (2, 4, Fraction(5, 2)), (3, 4, 2)],
                             (4, 3), ((1, 0), (0, 1), (1, 1), (2, 1)))
    d = 20
    binary = Instance.make("index 2^20", [(0, i, 1 if i == 1 else 6 + i % 3)
                           for i in range(1, d + 1)], (2,) * d,
                           tuple(tuple(int(i == j) for j in range(d)) for i in range(d)))
    huge = 2**55 * 5**20
    mixed = Instance.make("large mixed torsion", [(0, 1, 1), (0, 2, 1), (1, 2, 1),
                          (0, 3, 9), (0, 4, 11)], (huge, 6),
                          ((1, 0), (-2, 0), (0, 1), (3, 0)))
    for graph in (ordinary, binary, mixed):
        lam, best, winners, stats = solve(graph)
        ref, other = exhaustive_tree(graph, stats[-1][0])
        assert (best, winners) == (ref, other), graph.name
        if graph is binary:
            assert best == 4 and len(winners) == 2
        if graph is mixed:
            assert best == 6 and (0, 2, 1, 0, 0) in winners
        print(f"{graph.name}: lambda={Fraction(lam, graph.denominator)}, "
              f"minimum={Fraction(best, graph.denominator)}, ties={len(winners)}, "
              f"caps/cuts/prefix-mincuts/chain-nodes={stats}")
    print("PASS: all optimal witnesses match the independent spanning-tree enumeration.")


if __name__ == "__main__":
    main()
