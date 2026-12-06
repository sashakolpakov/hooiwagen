#!/usr/bin/env python3
"""Trim only within actual interface keys, then rank physical words under the rounded cap."""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, prod
from random import Random


@dataclass
class Row:
    modulus: int
    coeff: dict
    target: int = 0

    @property
    def support(self):
        return sum(1 << i for i in self.coeff)


class Bin:
    def __init__(self, energy):
        self.energy = energy
        self.count = 0
        self.ends = []
        self.choices = []

    def append(self, choice, count):
        self.count += count
        self.ends.append(self.count)
        self.choices.append(choice)


class Node:
    def __init__(self, rows, mask):
        self.mask = mask
        self.boundary = tuple(j for j, row in enumerate(rows)
                              if row.support & mask and row.support & ~mask)
        self.bins = {}
        self.inverse = {}
        self.left = self.right = self.site = None

    def fill(self, entry, rank, word):
        i = bisect_right(entry.ends, rank)
        offset = rank - (entry.ends[i-1] if i else 0)
        choice = entry.choices[i]
        if self.site is not None:
            word[self.site] = choice
        else:
            a, b = choice
            il, ir = divmod(offset, b.count)
            self.left.fill(a, il, word)
            self.right.fill(b, ir, word)

    def locate(self, word):
        if self.site is not None:
            return self.inverse[word[self.site]]
        a, il = self.left.locate(word)
        b, ir = self.right.locate(word)
        entry, offset = self.inverse[a, b]
        return entry, offset + il * b.count + ir


def cheapest_tree(d, rows):
    """Exact subset DP for minimum peak product of crossing row moduli.

    At the optimal peak, minimize the sum of child-product bounds over all joins.
    """
    full = (1 << d) - 1
    width = [prod(r.modulus for r in rows if r.support & s and r.support & ~s)
             for s in range(full + 1)]
    splits = 0

    def cuts(s):
        left = (s-1) & s
        while left:
            right = s ^ left
            if left < right:
                yield left, right
            left = (left-1) & s

    @cache
    def peak(s):
        nonlocal splits
        if not s & (s-1):
            return width[s]
        scores = []
        for left, right in cuts(s):
            splits += 1
            scores.append(max(width[s], peak(left), peak(right)))
        return min(scores)

    limit = peak(full)

    @cache
    def cheapest(s):
        if not s & (s-1):
            return 0, s.bit_length()-1
        best = None
        for left, right in cuts(s):
            if max(peak(left), peak(right)) <= limit:
                cl, tl = cheapest(left)
                cr, tr = cheapest(right)
                score = cl+cr+width[left]*width[right]
                if best is None or score < best[0]:
                    best = score, (tl, tr)
        return best

    cost, tree = cheapest(full)
    return tree, limit, cost, splits


def chain_order(d, rows):
    adjacent = [[] for _ in range(d)]
    for row in rows:
        a, b = row.coeff
        adjacent[a].append(b)
        adjacent[b].append(a)
    node = min(i for i, neighbors in enumerate(adjacent) if len(neighbors) == 1)
    path, previous = [node], None
    while True:
        remaining = [i for i in adjacent[node] if i != previous]
        if not remaining:
            break
        assert len(remaining) == 1
        previous, node = node, remaining[0]
        path.append(node)
    assert len(set(path)) == d
    tree = path[0]
    for site in path[1:]:
        tree = (tree, site)
    return tree


def build(tree, rows, digits, weights, stats):
    d = len(digits)
    raw = defaultdict(lambda: defaultdict(list))
    if isinstance(tree, int):
        site = tree
        node = Node(rows, 1 << site)
        node.site = site
        for x in digits[site]:
            if any((row.coeff[site]*x-row.target) % row.modulus for row in rows
                   if row.support == node.mask):
                continue
            residues = tuple(rows[j].coeff[site]*x % rows[j].modulus for j in node.boundary)
            raw[residues, bool(x)][weights[site]*x*x].append((x, 1))
    else:
        left, right = (build(t, rows, digits, weights, stats) for t in tree)
        node = Node(rows, left.mask | right.mask)
        node.left, node.right = left, right
        lp = {j: i for i, j in enumerate(left.boundary)}
        rp = {j: i for i, j in enumerate(right.boundary)}
        complete = sorted((set(lp) | set(rp)) - set(node.boundary))
        for (kl, nzl), lb in left.bins.items():
            for (kr, nzr), rb in right.bins.items():
                stats["key pairs tested"] += 1
                if any((kl[lp[j]] + kr[rp[j]] - rows[j].target) % rows[j].modulus
                       for j in complete):
                    continue
                residues = tuple(((kl[lp[j]] if j in lp else 0) +
                                  (kr[rp[j]] if j in rp else 0)) % rows[j].modulus
                                 for j in node.boundary)
                table = raw[residues, nzl or nzr]
                for a in lb:
                    for b in rb:
                        stats["bin pairs expanded"] += 1
                        table[a.energy + b.energy].append(((a, b), a.count*b.count))
    for key, table in raw.items():
        bins = []
        cumulative = 0
        run_start = 0
        for energy, choices in sorted(table.items()):
            mass = sum(count for _, count in choices)
            cumulative += mass
            if not bins or cumulative * 4*d > run_start * (4*d+1):
                bins.append(Bin(energy))
                run_start = cumulative
            entry = bins[-1]
            for choice, count in choices:
                node.inverse[choice] = entry, entry.count
                entry.append(choice, count)
        node.bins[key] = bins
        stats["energies before trim"] += len(table)
        stats["energies after trim"] += len(bins)
    stats["maximum stored keys"] = max(stats["maximum stored keys"], len(node.bins))
    return node


def check(digits, weights, rows, tree, exact, bulk, label):
    stats = Counter()
    root = build(tree, rows, digits, weights, stats)
    entries = root.bins[(), True]
    hist = {e.energy: e.count for e in entries}
    d = len(digits)
    alpha_num, alpha_den = (4*d+1)**(2*d-1), (4*d)**(2*d-1)
    true_total = sum(exact.values())
    assert sum(hist.values()) == true_total
    t = h = 0
    worst = (Fraction(1), None)
    for energy in sorted(set(hist) | set(exact)):
        t += exact[energy]
        h += hist.get(energy, 0)
        assert t <= h and h*alpha_den <= t*alpha_num
        if t < 4*d:
            assert t == h
        if t and Fraction(t, h) < worst[0]:
            worst = (Fraction(t, h), energy)
    minimum = min(exact)
    assert minimum == min(hist)
    print(f"{label}: root mass {true_total}/{prod(map(len, digits))}; "
          f"minimum={minimum}, physical/rounded={exact[minimum]}/{hist[minimum]}")
    print("  " + ", ".join(f"{key}={value}" for key, value in sorted(stats.items())))
    print(f"  least exact/rounded CDF ratio={worst[0]} at {worst[1]}")
    rng = Random(71)
    for cap in (minimum, bulk):
        admitted = [e for e in entries if e.energy <= cap]
        starts, ends, count = {}, [], 0
        for e in admitted:
            starts[e] = count
            count += e.count
            ends.append(count)
        affordable = sum(m for energy, m in exact.items() if energy <= cap)
        probes = (list(range(count)) if count <= 1000
                  else [0, count - 1] + [rng.randrange(count) for _ in range(250)])
        hits = 0
        for rank in probes:
            slot = bisect_right(ends, rank)
            entry = admitted[slot]
            word = [None] * d
            root.fill(entry, rank-starts[entry], word)
            dest, offset = root.locate(word)
            assert starts[dest]+offset == rank and any(word)
            assert all(sum(a*word[i] for i, a in row.coeff.items()) % row.modulus == row.target
                       for row in rows)
            q = sum(a*x*x for a, x in zip(weights, word))
            assert entry.energy <= q
            hits += q <= cap
        if len(probes) == count:
            assert hits == affordable
        print(f"  cap {cap}: exact/rounded={affordable}/{count}, {len(probes)} inversions")


def small_case():
    d, p, omega = 8, 17, 3
    high = 1 << 85
    weights = [high+5**i for i in range(d)]
    digits = [tuple(range(-2, 3))] * d
    rows = [Row(p, {i: pow(omega, i, p) for i in range(d)}),
            Row(3, {0: 1, 3: 2, 6: 1}), Row(5, {1: 1, 2: 2, 5: 1})]
    exact = Counter()
    for word in product(*digits):
        if any(word) and all(sum(a*word[i] for i, a in row.coeff.items()) % row.modulus == 0
                             for row in rows):
            exact[sum(a*x*x for a, x in zip(weights, word))] += 1
    tree, peak, estimate, splits = cheapest_tree(d, rows)
    print(f"small subset DP: tree={tree}, peak modulus product={peak}, "
          f"child-product sum={estimate}, splits tested={splits}")
    assert min(exact) < 9*min(weights)  # The cube includes the unrestricted global minimum.
    check(digits, weights, rows, tree, exact, 17*high+10000, "native row and two local checks")


def wide_group_case():
    d, p, high = 48, 7, 2**104+57
    order = list(range(d))
    Random(2026).shuffle(order)
    rows = [Row(p, {a: 1, b: -1}) for a, b in zip(order, order[1:])]
    tree = chain_order(d, rows)
    digits = [tuple(range(-p, p))]*d
    weights = [high]*d
    exact = Counter()
    for residue in range(p):
        for count in range(d+1):
            energy = high*(count*(residue-p)**2 + (d-count)*residue**2)
            if energy:
                exact[energy] += comb(d, count)
    assert sum(exact.values()) == p*2**d-1
    # Each row of the path-difference map can be prescribed recursively mod p.
    print(f"large image: (Z/{p})^{d-1}, order={p**(d-1)}, "
          "tree chosen by traversing the input adjacency graph")
    check(digits, weights, rows, tree, exact, 12*d*high, "chain of affine interfaces")


if __name__ == "__main__":
    small_case()
    wide_group_case()
