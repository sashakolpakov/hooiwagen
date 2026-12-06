#!/usr/bin/env python3
"""Blind dyadic-window parity, physical prefix decoding, and orbit preparation.

Only the trailing independent audit traverses a full physical shell. The main
pricer does explicitly traverse sparse child-label products. Its size is a
measured cost on these inputs. The hash seed and number of trials are fixed
before searching any grade.
"""

import argparse
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from random import Random


def signed_digits(bound):
    yield 0
    for size in range(1, isqrt(bound) + 1):
        yield size
        yield -size


@dataclass(frozen=True)
class Branch:
    crossings: tuple
    pieces: tuple
    cross_label: int


class LightWindows:
    def __init__(self, n, p, omega, grade, trials, seed):
        self.n, self.p, self.omega, self.grade = n, p, omega, grade
        self.light = (grade - 1) // 4
        self.weights = tuple(pow(omega, i, p) for i in range(n))
        self.work = Counter()
        self.catalog = lru_cache(None)(self._catalog)
        self.labels = lru_cache(None)(self._labels)
        self.branches = tuple(self._build_branches())
        self.width = max(1, (max(1, len(self.branches)) * p**4 - 1).bit_length())
        self.mask = (1 << self.width) - 1
        rng = Random(seed + grade)
        # Odd multipliers are permutations and b is uniform on the whole ring.
        self.hashes = tuple((rng.getrandbits(self.width) | 1,
                             rng.getrandbits(self.width)) for _ in range(trials))

    def _catalog(self, lo, hi, grade):
        """Actual bounded child words, built before any parent residue joins."""
        rows = []

        def visit(i, remaining, label, digits):
            self.work['catalog_recursion_nodes'] += 1
            if i == hi:
                if remaining == 0:
                    rows.append((label, digits))
                    self.work['catalog_partial_words'] += 1
                return
            for digit in signed_digits(remaining):
                visit(i + 1, remaining - digit * digit,
                      (label + self.weights[i] * digit) % self.p, digits + (digit,))

        visit(lo, grade, 0, ())
        return tuple(rows)

    def _labels(self, lo, hi, grade, fixed):
        counts = Counter()
        for label, digits in self.catalog(lo, hi, grade):
            self.work['catalog_prefix_inspections'] += 1
            if digits[:len(fixed)] == fixed:
                counts[label] += 1
        return tuple(sorted(r for r, c in counts.items() if c % 2))

    def _build_branches(self):
        e, t = self.grade, self.light
        for c in range(min(self.n, e // (t + 1)) + 1):
            for crossings in combinations(range(self.n), c):
                intervals = tuple(zip((0,) + tuple(i + 1 for i in crossings),
                                      crossings + (self.n,)))
                choices = [tuple(g for g in range(t + 1) if self.catalog(lo, hi, g))
                           for lo, hi in intervals]
                for grades in product(*choices):
                    remain = e - sum(grades)
                    if remain < c:
                        continue

                    def cross_digits(k, budget, chosen):
                        if k == c:
                            if budget == 0:
                                self.work['structural_branches'] += 1
                                pairs = tuple(zip(crossings, chosen))
                                label = sum(self.weights[i] * d for i, d in pairs)
                                yield Branch(pairs, tuple((lo, hi, g)
                                    for (lo, hi), g in zip(intervals, grades)), label % self.p)
                            return
                        for d in signed_digits(budget):
                            if d and d*d + grades[k] > t:
                                yield from cross_digits(k + 1, budget - d*d, chosen + (d,))

                    yield from cross_digits(0, remain, ())

    def price(self, prefix, chosen=None):
        """Return only parity bits. Never retain a matching joint label."""
        self.work['parity_queries'] += 1
        if chosen is None:
            result = [[0] * (self.width + 1) for _ in self.hashes]
        else:
            a, b = self.hashes[chosen[0]]
            threshold = 1 << (self.width - chosen[1])
            parity = 0
        for bid, branch in enumerate(self.branches):
            self.work['branch_visits'] += 1
            if any(i < len(prefix) and prefix[i] != d for i, d in branch.crossings):
                continue
            maps = [self.labels(lo, hi, g, prefix[lo:hi]) for lo, hi, g in branch.pieces]
            if not all(maps):
                continue
            last = set(maps[-1])
            for labels in product(*maps[:-1]):
                self.work['sparse_tuple_probes'] += 1
                if (-branch.cross_label - sum(labels)) % self.p not in last:
                    continue
                key = bid * self.p**4 + sum(r * self.p**j for j, r in enumerate(labels))
                if chosen is not None:
                    self.work['hash_evaluations'] += 1
                    parity ^= (((a * key + b) & self.mask) < threshold)
                else:
                    for h, (a, b) in enumerate(self.hashes):
                        self.work['hash_evaluations'] += 1
                        hv = (a * key + b) & self.mask
                        # The accepted windows are exactly 0,...,width-bit_length(hv).
                        for j in range(self.width - hv.bit_length() + 1):
                            result[h][j] ^= 1
        return result if chosen is None else parity

    def solve(self):
        bits = self.price(())
        chosen = next(((h, j) for h, row in enumerate(bits)
                       for j, odd in enumerate(row) if odd), None)
        if chosen is None:
            return None, None
        prefix, remaining = (), self.grade
        for _ in range(self.n):
            for d in signed_digits(remaining):
                if self.price(prefix + (d,), chosen):
                    prefix += (d,)
                    remaining -= d*d
                    break
            else:
                raise AssertionError('odd parent has no odd child')
        assert remaining == 0 and sum(x*w for x, w in zip(prefix, self.weights)) % self.p == 0
        return chosen, prefix


def reference(n, p, omega, cap):
    """Independent full-ball audit, with no use of partial labels or hash bits."""
    weights = tuple(pow(omega, i, p) for i in range(n))
    hits = defaultdict(set)
    nodes = 0

    def visit(x, remaining):
        nonlocal nodes
        nodes += 1
        if len(x) == n:
            if any(x) and sum(w*d for w, d in zip(weights, x)) % p == 0:
                hits[cap - remaining].add(x)
            return
        for d in range(-isqrt(remaining), isqrt(remaining) + 1):
            visit(x + (d,), remaining - d*d)

    visit((), cap)
    return hits, nodes


def run(n, p, omega, trials, seed):
    assert pow(omega, n, p) == p - 1 and n & (n - 1) == 0
    a = 1
    while (a + 1)**n <= p:
        a += 1
    cap = n*a*a
    log = []
    for e in range(1, cap + 1):
        source = LightWindows(n, p, omega, e, trials, seed)
        cost_before = source.work.copy()
        chosen, word = source.solve()
        log.append(dict(energy=e, light=source.light, width=source.width,
                        chosen=chosen, branches=len(source.branches),
                        preparation=dict(source.work),
                        queries_before_price=cost_before['parity_queries']))
        if word is not None:
            break
    else:
        raise RuntimeError('fixed hash menu exhausted through input cap')
    orbit = set()
    x = word
    for _ in range(2*n):
        orbit.add(x)
        x = (-x[-1],) + x[:-1]
    assert len(orbit) == 2*n and x == word
    rows = tuple(sorted(orbit))
    inverse = {x: j for j, x in enumerate(rows)}
    assert all(rows[inverse[x]] == x and inverse[rows[j]] == j for j, x in enumerate(rows))
    hits, nodes = reference(n, p, omega, e)
    assert min(hits) == e and orbit <= hits[e]
    stats = dict(n=n, p=p, omega=omega, fixed_seed=seed, hashes_per_grade=trials,
                 cap_from_pigeonhole=cap, trials=log, witness=word, orbit_size=len(rows),
                 reference_ball_nodes=nodes, ground_energy=e, reference_ground_count=len(hits[e]),
                 orbit_is_full_ground_shell=(orbit == hits[e]),
                 probability_on_ground='1', probability_per_orbit_word=f'1/{len(rows)}')
    return stats


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=8)
    parser.add_argument('--p', type=int, default=881)
    parser.add_argument('--omega', type=int, default=767)
    parser.add_argument('--trials', type=int, default=8)
    parser.add_argument('--seed', type=int, default=3209)
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.trials, args.seed), indent=2))
