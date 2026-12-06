"""Exact small-prime audit of exterior-weighted conductor count bounds."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import isqrt, prod


@dataclass
class Node:
    coords: tuple
    bins: list
    labels: list
    left: int | None
    right: int | None
    tensor: list


class Tower:
    def __init__(self, n, p, omega, cap, width, coarse_span=None):
        assert n >= 2 and n & (n - 1) == 0
        assert pow(omega, n, p) == p - 1
        self.n, self.p, self.omega, self.cap = n, p, omega, cap
        self.digits = list(range(-isqrt(cap), isqrt(cap) + 1))
        self.nodes = []

        def build(coords):
            left = right = None
            if len(coords) > 1:
                left = build(coords[::2])
                right = build(coords[1::2])
            step = 1 if len(coords) in (1, n) else width
            stop = min(p, isqrt(p) if coarse_span is None else coarse_span)
            bins = [list(range(lo, min(lo + step, stop))) for lo in range(0, stop, step)]
            bins.extend([[x] for x in range(stop, p)])
            labels = [i for i, cell in enumerate(bins) for _ in cell]
            tensor = []
            if left is not None:
                left_labels = self.nodes[left].labels
                right_labels = self.nodes[right].labels
                profiles = {}
                for x in range(p):
                    for y in range(p):
                        z = (x + y) % p
                        key = left_labels[x], right_labels[y], labels[z]
                        if key not in profiles:
                            profiles[key] = (Counter(), Counter(), Counter())
                        group = profiles[key]
                        for table, value in zip(group, (x, y, z)):
                            table[value] += 1
                for (i, j, k), (xs, ys, zs) in sorted(profiles.items()):
                    tensor.append((i, j, k, max(xs.values()), max(ys.values()),
                                   max(zs.values()), sum(zs.values())))
            self.nodes.append(Node(coords, bins, labels, left, right, tensor))
            return len(self.nodes) - 1

        self.root = build(tuple(range(n)))

    def table(self, size):
        return [[0] * size for _ in range(self.cap + 1)]

    def inside(self, prefix=()):
        h = []
        for node in self.nodes:
            table = self.table(len(node.bins))
            if node.left is None:
                position, = node.coords
                digits = [prefix[position]] if position < len(prefix) else self.digits
                for x in digits:
                    key = (x * pow(self.omega, position, self.p)) % self.p
                    table[x*x][node.labels[key]] += 1
            else:
                for i, j, k, _, _, top, _ in node.tensor:
                    for a in range(self.cap + 1):
                        weight = h[node.left][a][i] * top
                        if weight:
                            for b in range(self.cap - a + 1):
                                table[a+b][k] += weight * h[node.right][b][j]
            h.append(table)
        return h

    def bounds(self, h, grade):
        outside = [self.table(len(node.bins)) for node in self.nodes]
        outside[self.root][grade][0] = 1
        defect_bound = 0
        for idx in reversed(range(len(self.nodes))):
            node = self.nodes[idx]
            if node.left is None:
                continue
            for i, j, k, at_left, at_right, top, total in node.tensor:
                defect = len(node.bins[k]) * top - total
                for e in range(grade + 1):
                    outer = outside[idx][e][k]
                    if not outer:
                        continue
                    for a in range(e+1):
                        b = e-a
                        l, r = h[node.left][a][i], h[node.right][b][j]
                        outside[node.left][a][i] += outer * r * at_left
                        outside[node.right][b][j] += outer * l * at_right
                        defect_bound += outer * l * r * defect
        upper = h[self.root][grade][0]
        return upper, defect_bound

    def local_floor(self, h, grade):
        # Exact external adjoints at all residues in this small audit.
        exterior = [self.table(self.p) for _ in self.nodes]
        exterior[self.root][grade][0] = 1
        exact_defect = 0
        local = []
        for idx in reversed(range(len(self.nodes))):
            node = self.nodes[idx]
            if node.left is None:
                continue
            floor = Fraction(1)
            left, right = self.nodes[node.left], self.nodes[node.right]
            for e in range(grade+1):
                for s, outer in enumerate(exterior[idx][e]):
                    upper = h[idx][e][node.labels[s]]
                    if not outer or not upper:
                        continue
                    count = 0
                    for a in range(e+1):
                        b = e-a
                        for x in range(self.p):
                            y = (s-x) % self.p
                            l, r = h[node.left][a][left.labels[x]], h[node.right][b][right.labels[y]]
                            exterior[node.left][a][x] += r * outer
                            exterior[node.right][b][y] += l * outer
                            count += l*r
                    assert count <= upper
                    exact_defect += outer*(upper-count)
                    floor = min(floor, Fraction(count, upper))
            local.append(floor)
        return exact_defect, prod(local)

    def decode(self, h, idx, e, s, rank):
        node = self.nodes[idx]
        assert 0 <= rank < h[idx][e][node.labels[s]]
        if node.left is None:
            pos, = node.coords
            words = [x for x in self.digits if x*x == e and
                     x*pow(self.omega, pos, self.p) % self.p == s]
            return {pos: words[rank]}
        left, right = self.nodes[node.left], self.nodes[node.right]
        for a in range(e+1):
            b = e-a
            for x in range(self.p):
                y = (s-x) % self.p
                l, r = h[node.left][a][left.labels[x]], h[node.right][b][right.labels[y]]
                if rank >= l*r:
                    rank -= l*r
                    continue
                lr, rr = divmod(rank, r)
                lhs = self.decode(h, node.left, a, x, lr)
                rhs = self.decode(h, node.right, b, y, rr)
                return None if lhs is None or rhs is None else lhs | rhs
        return None

    def direct(self):
        shells = [set() for _ in range(self.cap+1)]

        def visit(digits, e, r):
            if len(digits) == self.n:
                if not r:
                    shells[e].add(tuple(digits))
                return
            weight = pow(self.omega, len(digits), self.p)
            for x in self.digits:
                if e+x*x <= self.cap:
                    visit(digits+[x], e+x*x, (r+x*weight) % self.p)

        visit([], 0, 0)
        return shells

    def positive_state(self, grade):
        @cache
        def mass(prefix):
            upper, defect = self.bounds(self.inside(prefix), grade)
            return upper - defect

        distribution = {}

        def visit(prefix, probability):
            if len(prefix) == self.n:
                distribution[prefix] = probability
                return
            prices = {prefix+(x,): mass(prefix+(x,)) for x in self.digits
                      if sum(v*v for v in prefix)+x*x <= grade}
            assert sum(prices.values()) == mass(prefix)
            positive = sum(max(0, v) for v in prices.values())
            for branch, value in prices.items():
                if value > 0:
                    visit(branch, probability * Fraction(value, positive))

        if mass(()) > 0:
            visit((), Fraction(1))
            assert sum(distribution.values()) == 1
        return distribution, mass.cache_info().misses


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--prime", type=int, default=17)
    parser.add_argument("--omega", type=int, default=2)
    parser.add_argument("--cap", type=int, default=None,
                        help="override the coefficient-box pigeonhole cap")
    parser.add_argument("--width", type=int, default=2)
    parser.add_argument("--coarse-span", type=int, default=None,
                        help="coarsen only this initial residue interval (default floor square root of p)")
    args = parser.parse_args()
    if args.cap is None:
        a = 1
        while (a+1)**args.n <= args.prime:
            a += 1
        args.cap = args.n*a*a
    tree = Tower(args.n, args.prime, args.omega, args.cap, args.width, args.coarse_span)
    h = tree.inside()
    direct = tree.direct()
    print("input cap", args.cap)
    print("grade  physical  upper  exact_first_defect  exterior_bound  local_product")
    lower_grades_excluded = True
    for e in range(1, args.cap+1):
        upper, defect = tree.bounds(h, e)
        first, local = tree.local_floor(h, e)
        assert upper - defect <= len(direct[e]) <= upper
        assert upper - len(direct[e]) <= first <= defect
        recovered = []
        for rank in range(upper):
            word = tree.decode(h, tree.root, e, 0, rank)
            if word is not None:
                recovered.append(tuple(word[i] for i in range(args.n)))
        assert set(recovered) == direct[e] and len(recovered) == len(direct[e])
        print(e, len(direct[e]), upper, first, defect, local)
        if upper > defect:
            law, calls = tree.positive_state(e)
            assert set(law) <= direct[e]
            print("  clipped state", len(law), "words;", calls, "prefixes;",
                  "probabilities", sorted(set(law.values())))
            if lower_grades_excluded:
                print("  first positive energy certified", e,
                      "physical count interval", (2*args.n*((upper-defect+2*args.n-1)//(2*args.n)),
                                                  2*args.n*(upper//(2*args.n))))
                break
        lower_grades_excluded &= upper < 2*args.n


if __name__ == "__main__":
    main()
