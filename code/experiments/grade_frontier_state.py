"""Rank the physical state when small-grade child tables force one heavy path.

No array indexed by p. Exact grade tables are sparse and their construction and
query costs are reported. The large fixture is an ordinary unweighted native
prime lattice, not a planted upper table.
"""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt


class Node:
    def __init__(self, positions, weights, p, t, stats):
        self.positions = positions
        self.p, self.t, self.cap, self.stats = p, t, 2*t+1, stats
        self.atom = len(positions) <= 4
        self.exact, self.high, self.total, self.peak = {}, {}, {}, {}
        self.accepted = {}
        if self.atom:
            self.physical = defaultdict(list)
            digits = range(-isqrt(self.cap), isqrt(self.cap)+1)
            for word in product(digits, repeat=len(positions)):
                stats["base digit tuples"] += 1
                energy = sum(x*x for x in word)
                if energy <= self.cap:
                    residue = sum(x*weights[i] for i, x in zip(positions, word)) % p
                    self.physical[energy, residue].append(word)
            self.exact = {e: {} for e in range(self.cap+1)}
            for (e, r), words in self.physical.items():
                self.exact[e][r] = len(words)
        else:
            self.left = Node(positions[::2], weights, p, t, stats)
            self.right = Node(positions[1::2], weights, p, t, stats)
            for e in range(t+1):
                counts = Counter()
                for a in range(e+1):
                    left, right = self.left.exact[a], self.right.exact[e-a]
                    stats["low table pair products"] += len(left)*len(right)
                    for u, u_count in left.items():
                        for v, v_count in right.items():
                            counts[(u+v) % p] += u_count*v_count
                self.exact[e] = dict(counts)
        for e in range(self.cap+1):
            if e in self.exact:
                values = self.exact[e]
                self.total[e] = sum(values.values())
                self.peak[e] = max(values.values(), default=0)
                stats["stored exact residue entries"] += len(values)
                stats["max distinct table values including zero"] = max(
                    stats["max distinct table values including zero"], len(set(values.values()) | {0}))
            else:
                left, right = self.left, self.right
                self.high[e] = sum(min(left.peak[a]*right.total[e-a], left.total[a]*right.peak[e-a])
                                   for a in range(e+1))
                stats["constant high tables"] += 1
                self.total[e] = p * self.high[e]
                self.peak[e] = self.high[e]

    def all_residue_width(self):
        if self.atom:
            return [0 if self.total[e] else -1 for e in range(self.cap+1)]
        left = self.left.all_residue_width()
        right = self.right.all_residue_width()
        result = []
        for e in range(self.cap+1):
            ordinary = 0
            width = -1
            for a in range(e+1):
                b = e-a
                self.stats["all-residue width split tests"] += 1
                term = self.left.total[a]*self.right.total[b]
                ordinary += term
                if term:
                    width = max(width, left[a]+right[b])
            assert self.total[e] >= ordinary
            if self.total[e] > ordinary:
                width = max(width, 1)
            result.append(width)
        return result

    def join(self, e, r, keep):
        # The exact-side choices fix a unique label on the opposite side.
        ordinary = marked_children = physical = 0
        matches = []
        for a in range(e+1):
            b = e-a
            left, right = self.left, self.right
            left_table = left.exact.get(a)
            right_table = right.exact.get(b)
            assert left_table is not None or right_table is not None
            swap = left_table is None or (right_table is not None and len(right_table) < len(left_table))
            if swap:
                side, other, side_e, other_e = right, left, b, a
                side_table, other_table = right_table, left_table
            else:
                side, other, side_e, other_e = left, right, a, b
                side_table, other_table = left_table, right_table
            self.stats["exact-side label reads"] += len(side_table)
            if other_table is None:
                const = other.high[other_e]
                if not const:
                    continue
                ordinary += const * side.total[side_e]
            for u, first_count in side_table.items():
                v = (r-u) % self.p
                if other_table is None:
                    second_count = other.count(other_e, v)
                    marked_children += first_count * (const - second_count)
                else:
                    second_count = other_table.get(v, 0)
                    ordinary += first_count * second_count
                if second_count:
                    contribution = first_count * second_count
                    physical += contribution
                    if keep:
                        if swap:
                            matches.append((a, v, b, u, second_count, first_count))
                        else:
                            matches.append((a, u, b, v, first_count, second_count))
        if e in self.high:
            local_ghost = self.high[e] - ordinary
            assert local_ghost >= 0
            # A marked child and a marked parent are mutually exclusive.
            assert self.high[e] - local_ghost - marked_children == physical
        return physical, matches

    def count(self, e, r):
        if e in self.exact:
            return self.exact[e].get(r, 0)
        key = e, r
        if key in self.accepted:
            return self.accepted[key][0]
        self.stats["heavy target contractions"] += 1
        number, matches = self.join(e, r, True)
        if number:
            self.accepted[key] = (number, matches)
            self.stats["retained positive heavy targets"] += 1
        return number

    def choices(self, e, r):
        if e in self.high:
            return self.accepted[e, r][1]
        return self.join(e, r, True)[1]

    def unrank(self, e, r, rank):
        if self.atom:
            return self.physical[e, r][rank]
        for a, u, b, v, nl, nr in self.choices(e, r):
            if rank < nl*nr:
                i, j = divmod(rank, nr)
                even = self.left.unrank(a, u, i)
                odd = self.right.unrank(b, v, j)
                return tuple(x for pair in zip(even, odd) for x in pair)
            rank -= nl*nr
        raise ValueError("physical rank outside shell")

    def rank(self, word, weights):
        e = sum(x*x for x in word)
        r = sum(x*weights[i] for x, i in zip(word, self.positions)) % self.p
        if self.atom:
            return self.physical[e, r].index(word)
        even, odd = word[::2], word[1::2]
        a0 = sum(x*x for x in even)
        u0 = sum(x*weights[i] for x, i in zip(even, self.left.positions)) % self.p
        offset = 0
        for a, u, _, _, nl, nr in self.choices(e, r):
            if (a, u) == (a0, u0):
                return offset + nr*self.left.rank(even, weights) + self.right.rank(odd, weights)
            offset += nl*nr
        raise ValueError("unrepresented word")


def search(n, p, omega, max_threshold):
    assert pow(omega, n, p) == p-1
    weights = [pow(omega, i, p) for i in range(n)]
    stats = Counter()
    earlier = 0
    for t in range(max_threshold+1):
        root = Node(tuple(range(n)), weights, p, t, stats)
        widths = root.all_residue_width()
        for e in range(earlier+1, 2*t+2):
            assert widths[e] <= e // (t+1)
            count = root.count(e, 0)
            upper = root.high[e] if e in root.high else root.exact[e].get(0, 0)
            print("  threshold, grade, global width, root upper, marked, physical:",
                  (t, e, widths[e], upper, upper-count, count))
            if count:
                state = set()
                for k in range(count):
                    word = root.unrank(e, 0, k)
                    assert sum(x*x for x in word) == e
                    assert sum(x*w for x, w in zip(word, weights)) % p == 0
                    assert root.rank(word, weights) == k and word not in state
                    state.add(word)
                print("  verified rankings:", len(state), "charged operations:", dict(stats))
                return e, state
        earlier = 2*t+1
    raise ValueError("supplied threshold budget exhausted")


def main():
    for n, p, omega, budget in [(8, 17, 3, 2), (128, 6394600193, 2277866849, 2)]:
        print("Native input:", (n, p, omega))
        energy, state = search(n, p, omega, budget)
        # Independent known-shell checks only after preparation.
        if n == 8:
            direct = {word for word in product((-1, 0, 1), repeat=n)
                      if sum(x*x for x in word) == energy and
                      sum(x*pow(omega,i,p) for i,x in enumerate(word)) % p == 0}
            assert energy == 3 and state == direct
        else:
            audit = tuple(int(i in (0, 1, 10, 14, 106)) for i in range(n))
            orbit = set()
            for _ in range(2*n):
                orbit.add(audit)
                audit = (-audit[-1],) + audit[:-1]
            assert energy == 5 and state == orbit


if __name__ == "__main__":
    main()
