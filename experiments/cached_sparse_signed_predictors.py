"""Cache conditional first-order marked moments for sparse predictor previews."""

from functools import cache
from math import comb

from overflow_physical_polynomial_source import MarkedMoments


class SparsePinTape:
    def __init__(self, edges, layer, bridge, terminal, target, work):
        self.target = target
        self.work = work
        self.backend = MarkedMoments(1, 4)
        n = len(edges)
        live = [None] * (n + 1)
        live[n] = {terminal}
        backwards = [None] * n
        for i in range(n - 1, -1, -1):
            backwards[i] = [
                a
                for a in edges[i]
                if a[1] in live[i + 1] and (i != layer or a[0] == bridge)
            ]
            live[i] = {a[0] for a in backwards[i]}
        root = (0, 0)
        self.edges = []
        attained = {root}
        for stage in backwards:
            arcs = [a for a in stage if a[0] in attained]
            self.edges.append(arcs)
            attained = {a[1] for a in arcs}
        self.work["tight_chart_arcs"] = sum(len(x) for x in self.edges)
        self.prefix = [{root: self.backend.origin()}]
        for i in range(n):
            self.prefix.append(self.extend(i, self.prefix[-1]))
        self.suffix = [None] * (n + 1)
        self.suffix[n] = {terminal: self.backend.origin()}
        for i in range(n - 1, -1, -1):
            destinations = {}
            for src, dst, digit, error in self.edges[i]:
                incoming = self.suffix[i + 1].get(dst)
                if incoming is not None:
                    self.work["cached_pin_arc_updates"] += 1
                    self.backend.add_arc(
                        destinations.setdefault(src, {}), incoming, i, digit, error
                    )
            self.suffix[i] = destinations
        self.pinned_cache = {}

    def extend(self, site, initial, pattern=None):
        states = {}
        for src, dst, digit, error in self.edges[site]:
            if src in initial and (pattern is None or digit == pattern):
                self.work["cached_pin_arc_updates"] += 1
                self.backend.add_arc(
                    states.setdefault(dst, {}), initial[src], site, digit, error
                )
        return states

    def first_pin_to(self, pos, char, last):
        key = pos, char, last
        if key not in self.pinned_cache:
            if last == pos + 1:
                self.pinned_cache[key] = self.extend(pos, self.prefix[pos], char)
            else:
                prev = self.first_pin_to(pos, char, last - 1)
                self.pinned_cache[key] = self.extend(last - 1, prev)
        return self.pinned_cache[key]

    def moment(self, positions, pattern):
        if len(positions) == 1:
            site = positions[0]
            states = self.first_pin_to(site, pattern[0], site + 1)
        else:
            first, site = positions
            initial = self.first_pin_to(first, pattern[0], site)
            states = self.extend(site, initial, pattern[1])
        if not states:
            return None
        fits = [(data, self.suffix[site + 1][node]) for node, data in states.items()]

        @cache
        def valuation(mark, k):
            result = 0
            before = tuple(j for j in mark if j <= site)
            after = tuple(j for j in mark if j > site)
            for prefix, suffix in fits:
                a = prefix.get(before)
                b = suffix.get(after)
                if a is None or b is None:
                    continue
                translated = self.backend.shift(b, -self.target)
                result += sum(
                    comb(k, j) * a[j] * translated[k - j] for j in range(k + 1)
                )
            self.work["cached_pin_moment_prices"] += 1
            return result

        return valuation
