#!/usr/bin/env python3
"""Exact translated subset pricing: NSZ Enum(kappa), not general CVP.

Run with python3 experiments/superbase_pricing.py. A supplied obtuse-superbase
graph represents b_0=-sum(b_i). All subsets, hence both facet orientations,
are priced; some subsets need not themselves define facets. Exhaustive
subset enumeration is confined to the independent small regression tests.
"""

from collections import deque
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import lcm
from random import Random

import networkx as nx
from superbase_layers import Instance


def mask(indices):
    return sum(1 << i for i in indices)


class Pricer:
    def __init__(self, graph, translation):
        self.graph, self.w, self.n = graph, tuple(map(F, translation)), graph.vertices
        assert len(self.w) == self.n
        unary = [F(0)] * self.n
        for i, j, c in graph.edges:
            delta = 2 * c * (self.w[i] - self.w[j])
            unary[i] += delta
            unary[j] -= delta
        self.scale = lcm(*(x.denominator for x in unary))
        unary = [int(x * self.scale) for x in unary]
        self.offset = sum(min(0, x) for x in unary)
        self.infinity = 1 + sum(c * self.scale for _, _, c in graph.edges) + sum(map(abs, unary))
        self.network = nx.DiGraph()
        self.network.add_nodes_from(range(self.n + 2))
        for i, j, c in graph.edges:
            self.network.add_edge(i, j, capacity=c * self.scale)
            self.network.add_edge(j, i, capacity=c * self.scale)
        for i, c in enumerate(unary):
            self.network.add_edge(i, self.n + 1, capacity=max(c, 0))
            self.network.add_edge(self.n, i, capacity=max(-c, 0))
        self.flow_calls = 0

    def word(self, subset):
        return tuple(w + ((subset >> i) & 1) for i, w in enumerate(self.w))

    def value(self, subset):
        return self.graph.energy(self.word(subset)) / self.graph.denominator

    def label(self, subset):
        return self.graph.syndrome(tuple((subset >> i) & 1 for i in range(self.n)))

    @cache
    def cut(self, inside, outside):
        """Residual SOURCE reachability gives the inclusion-minimal minimizer."""
        assert not inside & outside
        self.flow_calls += 1
        network, source, sink = self.network.copy(), self.n, self.n + 1
        for i in range(self.n):
            if inside >> i & 1:
                network[source][i]["capacity"] += self.infinity
            if outside >> i & 1:
                network[i][sink]["capacity"] += self.infinity
        residual = nx.algorithms.flow.edmonds_karp(network, source, sink)
        reached, queue = {source}, deque([source])
        while queue:
            u = queue.popleft()
            for v, edge in residual[u].items():
                if v not in reached and edge["capacity"] > edge["flow"]:
                    reached.add(v)
                    queue.append(v)
        subset = mask(i for i in range(self.n) if i in reached)
        assert subset & inside == inside and not subset & outside
        value = (self.graph.energy(self.w) +
                 F(residual.graph["flow_value"] + self.offset, self.scale)) / self.graph.denominator
        assert value == self.value(subset)
        return value, subset

    def bases(self, proper, nonzero):
        """Pin cover for proper cuts and for excluding the zero translated word."""
        bases = {(0, 0)}
        if proper:
            bases = {(1 << i, 1 << j) for i in range(self.n)
                     for j in range(self.n) if i != j}
        forbidden = set()
        if nonzero:
            for bit0 in (0, 1):
                indicator = [self.w[0] + bit0 - w for w in self.w]
                if all(x in (0, 1) for x in indicator):
                    forbidden.add(mask(i for i, x in enumerate(indicator) if x))
        for excluded in forbidden:
            refined = set()
            for a, b in bases:
                for i in range(self.n):
                    aa = a | (0 if excluded >> i & 1 else 1 << i)
                    bb = b | (1 << i if excluded >> i & 1 else 0)
                    if not aa & bb:
                        refined.add((aa, bb))
            bases = refined
        return sorted(bases)


def enum_price(pricer, prime, proper=False, nonzero=False):
    """NSZ Enum(sum(e_i-1)); return one exact optimum per feasible label."""
    assert prime >= 2       # The caller supplies the common prime.
    for order in pricer.graph.moduli:
        while order % prime == 0:
            order //= prime
        assert order == 1, "Cyclic orders must be powers of the supplied prime"
    kappa, best = sum(e - 1 for e in pricer.graph.moduli), {}
    for a0, b0 in pricer.bases(proper, nonzero):
        free = [i for i in range(pricer.n) if not (a0 | b0) >> i & 1]
        for size_a in range(min(kappa, len(free)) + 1):
            for a in combinations(free, size_a):
                remaining = [i for i in free if i not in a]
                for size_b in range(min(kappa, len(remaining)) + 1):
                    for b in combinations(remaining, size_b):
                        value, subset = pricer.cut(a0 | mask(a), b0 | mask(b))
                        label = pricer.label(subset)
                        if label not in best or value < best[label][0]:
                            best[label] = value, subset
    return best


def allowed(pricer, subset, proper, nonzero):
    return ((not proper or subset not in (0, (1 << pricer.n) - 1)) and
            (not nonzero or len(set(pricer.word(subset))) > 1))


def brute(pricer, proper=False, nonzero=False):
    best = {}
    for subset in range(1 << pricer.n):
        if allowed(pricer, subset, proper, nonzero):
            value, label = pricer.value(subset), pricer.label(subset)
            if label not in best or value < best[label][0]:
                best[label] = value, subset
    return best


def main():
    specs = [
        ("parity masks", 2, (2, 2, 2), ((1, 0, 1), (0, 1, 1), (1, 1, 0), (1, 0, 0), (0, 0, 0)),
         (F(1, 2), F(-1, 3), F(2, 3), F(-1, 2), F(1, 4))),
        ("order four", 2, (4,), ((1,), (2,), (1,), (3,), (0,)), (F(1, 3), F(-2, 3), F(1, 2), F(2, 3), F(-1, 4))),
        ("mixed order four", 2, (2, 4), ((1, 1), (0, 2), (1, 3), (0, 0)), (F(-1, 2), F(1, 2), F(1, 3), F(2, 3))),
        ("odd prime", 3, (3,), ((1,), (2,), (0,), (1,)), (F(1, 2), F(-1, 2), F(1, 3), F(-1, 3))),
        ("unreachable labels", 2, (4,), ((2,), (0,), (2,)), (F(1, 3), F(-1, 2), F(2, 3))),
        ("zero ties", 2, (2,), ((1,), (0,), (1,)), (0, 0, 0)),
        ("zero only residue", 2, (4,), ((1,),), (0,)),
        ("translated zero", 2, (2, 2), ((1, 0), (0, 1), (1, 1)), (1, 0, 0)),
        ("trivial group", 2, (), ((), (), ()), (F(1, 2), F(-1, 2), F(1, 3))),
    ]
    rng = Random(20261202)
    for j in range(8):
        d, orders = rng.randrange(3, 5), ((2,), (2, 2), (4,))[j % 3]
        labels = tuple(tuple(rng.randrange(e) for e in orders) for _ in range(d))
        w = tuple(F(rng.randrange(-3, 4), rng.randrange(2, 5)) for _ in range(d))
        specs.append((f"random {j}", 2, orders, labels, w))
    modes = flows = instances = 0
    for name, prime, orders, labels, w in specs:
        n = 1 + len(labels)
        edges = [(i, j, F(1 + (i + 2*j) % 3, 2))
                 for i in range(n) for j in range(i+1, n)]
        graph = Instance.make(name, edges, orders, labels)
        for sign in (1, -1):
            pricer = Pricer(graph, (0, *(sign * F(x) for x in w)))
            for proper, nonzero in product((False, True), repeat=2):
                actual, expected = enum_price(pricer, prime, proper, nonzero), brute(pricer, proper, nonzero)
                assert actual.keys() == expected.keys()
                for label, (value, subset) in actual.items():
                    assert value == expected[label][0] and pricer.label(subset) == label
                    assert allowed(pricer, subset, proper, nonzero)
                modes += 1
            flows += pricer.flow_calls
            instances += 1
    # Exhaustive tie regression: source side equals the intersection of ALL minimizers.
    tie_checks = 0
    graph = Instance.make("ties", [(i, j, F(1, 2)) for i in range(4) for j in range(i+1, 4)], (), ((), (), ()))
    for w in ((0, 0, 0, 0), (0, F(1, 2), F(-1, 2), 0), (0, 1, -1, F(1, 2))):
        pricer = Pricer(graph, w)
        for status in product(range(3), repeat=4):
            a, b = mask(i for i, s in enumerate(status) if s == 1), mask(i for i, s in enumerate(status) if s == 2)
            feasible = [s for s in range(16) if s & a == a and not s & b]
            value = min(pricer.value(s) for s in feasible)
            intersection = 15
            for s in feasible:
                if pricer.value(s) == value:
                    intersection &= s
            assert pricer.cut(a, b) == (value, intersection)
            tie_checks += 1
    print(f"PASS: {instances} instances, {modes} exact prices/feasibility checks, "
          f"{tie_checks} minimal-source tie checks; {flows} integer maxflows.")


if __name__ == "__main__":
    main()
