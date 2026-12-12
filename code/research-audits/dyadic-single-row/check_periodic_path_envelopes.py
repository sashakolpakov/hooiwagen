"""Bounded exact replay of the batched path envelope and second-witness query."""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import lcm

from sympy import Matrix, Rational, eye, floor
from sympy.matrices.normalforms import hermite_normal_form

from check_periodic_path_separators import PathSearch, check_direct


@dataclass(frozen=True)
class Line:
    slope: Rational
    intercept: Rational
    identity: int

    def value(self, x):
        return self.slope * x + self.intercept


class Hull:
    def __init__(self, candidates):
        self.lines = []
        self.breaks = []
        for line in sorted(candidates, key=lambda v: (-v.slope, v.intercept, v.identity)):
            if self.lines and self.lines[-1].slope == line.slope:
                continue
            while self.lines:
                last = self.lines[-1]
                crossing = (line.intercept - last.intercept) / (last.slope - line.slope)
                if not self.breaks or crossing > self.breaks[-1]:
                    self.breaks.append(crossing)
                    break
                self.lines.pop()
                self.breaks.pop()
            self.lines.append(line)
        assert len(self.lines) == len(self.breaks) + 1

    def best(self, x):
        return self.lines[bisect_right(self.breaks, x)]


class EnvelopeTree:
    """One leaf per physical identity, including coincident lines."""
    def __init__(self, candidates):
        self.hull = Hull(candidates)
        self.left = self.right = None
        if len(candidates) > 1:
            mid = len(candidates) // 2
            self.first_right = candidates[mid].identity
            self.left = EnvelopeTree(candidates[:mid])
            self.right = EnvelopeTree(candidates[mid:])

    def first_two(self, x):
        first = self.hull.best(x)
        node = self
        alternatives = []
        while node.left is not None:
            if first.identity < node.first_right:
                alternatives.append(node.right.hull.best(x))
                node = node.left
            else:
                alternatives.append(node.left.hull.best(x))
                node = node.right
        # Prefer an identical supporting line when different words tie.
        second = min(alternatives, key=lambda line: (line.value(x), line.slope != first.slope, line.identity))
        assert second.identity != first.identity
        return first, second


def fractional(values):
    return tuple(x - floor(x) for x in values)


def along(vector, direction, step):
    return tuple(v + step*a for v, a in zip(vector, direction))


def integral_hnf(matrix):
    assert all(x.is_Integer for x in matrix)
    return hermite_normal_form(Matrix(matrix.rows, matrix.cols, [int(x) for x in matrix]))


def keys(gram, source_center, sites):
    """HNF quotient representatives for the entire affine offset set."""
    if not sites:
        return {()}
    image = hermite_normal_form(gram.extract(sites, range(gram.rows)))
    local = gram.extract(sites, sites)
    quotient = integral_hnf(image.inv() * local)
    coordinates = [range(int(x)) for x in quotient.diagonal()]
    expected = int(quotient.det())
    assert 1 <= expected <= 64
    inverse = local.inv()
    affine = (gram*source_center).extract(sites, [0])
    result = {fractional(inverse*(affine + image*Matrix(v))) for v in product(*coordinates)}
    assert len(result) == expected
    return result


def reduced_group_key(direction, period):
    if not direction:
        return lambda _: ()
    lattice = (period*eye(len(direction))).row_join(period*Matrix(direction))
    inverse = (integral_hnf(lattice) / period).inv()
    return lambda u: fractional(inverse*Matrix(u))


def batched(gram, written_center, priority):
    stats = Counter()
    d = Matrix(written_center)

    def build(sites):
        if not sites:
            return {(): ((0, ()),)}
        pivot = min(sites, key=priority.index)
        pos = sites.index(pivot)
        left, right = sites[:pos], sites[pos+1:]
        children = (build(left), build(right))
        joint = left + right
        direction = tuple(gram.extract(joint, joint).inv()*gram.extract(joint, [pivot])) if joint else ()
        period = lcm(1, *(int(x.q) for x in direction))
        alpha = 1 / gram.extract(sites, sites).inv()[pos, pos]
        cycle_key = reduced_group_key(direction, period)
        groups = defaultdict(list)
        for c in sorted(keys(gram, d, sites)):
            u = along(c[:pos] + c[pos+1:], direction, c[pos])
            groups[cycle_key(u)].append((c, u))

        table = {}
        visited_joint = set()
        for group in groups.values():
            if len(group) > 1 and period > 1:
                stats["reused_nontrivial_cycles"] += 1
            seed = group[0][1]
            phases = [fractional(along(seed, direction, r)) for r in range(period)]
            numbers = {phase: r for r, phase in enumerate(phases)}
            assert len(numbers) == period and not visited_joint.intersection(numbers)
            visited_joint.update(numbers)
            lines, choices = [], []
            for r, phase in enumerate(phases):
                first = children[0][phase[:pos]]
                last = children[1][phase[pos:]]
                pairs = sorted((s+t, x+y) for s, x in first for t, y in last)[:2]
                for v in (-1, 0, 1):
                    center = r + v*period
                    for cost, vector in pairs:
                        lines.append(Line(-2*alpha*center, cost+alpha*center**2, len(lines)))
                        choices.append((r, v, vector))
            tree = EnvelopeTree(lines)
            for c, u in group:
                r0 = numbers[fractional(u)]
                m = int(floor((r0-c[pos])/period))
                xi = r0-c[pos]-m*period
                assert 0 <= xi < period
                selected = tree.first_two(xi)
                if selected[0].value(xi) == selected[1].value(xi):
                    stats["tied_queries"] += 1
                if (selected[0].slope, selected[0].intercept) == (selected[1].slope, selected[1].intercept):
                    stats["coincident_winners"] += 1
                words = []
                for line in selected:
                    r, v, child = choices[line.identity]
                    t = r-r0+(m+v)*period
                    shift = tuple(x-y for x, y in zip(along(u, direction, t), phases[r]))
                    assert all(z.is_Integer for z in shift)
                    restored = tuple(x-int(z) for x, z in zip(child, shift))
                    vector = restored[:pos] + (t,) + restored[pos:]
                    words.append((line.value(xi)+alpha*xi**2, vector))
                table[c] = words
        assert visited_joint == keys(gram, d, joint)
        for c, words in table.items():
            check_direct(gram.extract(sites, sites), c, words)
        stats["parents"] += len(table)
        stats["joint_phases"] += len(visited_joint)
        stats["cycles"] += len(groups)
        stats["separate_transitions"] += len(table)*period
        return table

    root = build(tuple(range(gram.rows)))[fractional(d)]
    answer = [(cost, tuple(x-int(floor(y)) for x, y in zip(vector, d))) for cost, vector in root]
    return answer, stats


def run():
    fixtures = [
        ("half-pivot", Matrix([[2]]), ["5/2"], [0]),
        ("tied-children", eye(3), ["1/2", "-1/2", "3/2"], [1, 0, 2]),
        ("shear-2", Matrix([[1, 2, 0], [2, 5, 2], [0, 2, 5]]),
         ["5/3", "-3/4", "1/5"], [0, 1, 2]),
        ("two-cycles", Matrix([[3, 2, 0], [2, 6, -3], [0, -3, 5]]),
         ["-7/4", "2/3", "4/5"], [2, 0, 1]),
    ]
    print("case               grades           parents phases cycles separate reuse ties coincident")
    total = Counter()
    for name, gram, entries, priority in fixtures:
        center = tuple(map(Rational, entries))
        answer, stats = batched(gram, center, priority)
        reference, _ = PathSearch(gram).solve(center)
        costs = [entry[0] for entry in answer]
        assert costs == [entry[0] for entry in reference]
        check_direct(gram, center, answer)
        if name == "tied-children":
            assert stats["coincident_winners"] >= 1
        if name == "two-cycles":
            assert stats["reused_nontrivial_cycles"] >= 2
        total.update(stats)
        grades = ",".join(map(str, costs))
        print(f"{name:16s} {grades:17s}", *(stats[key] for key in
              ("parents", "joint_phases", "cycles", "separate_transitions",
               "reused_nontrivial_cycles", "tied_queries", "coincident_winners")))
    print(f"{total['parents']} local two-word checks against complete boxes; four root reference checks")


if __name__ == "__main__":
    run()
