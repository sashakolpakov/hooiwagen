"""Exact replay for PERIODIC_PATH_SEPARATOR_SEARCH.md (Python and SymPy)."""

from functools import cache
from heapq import nsmallest
from itertools import product
from math import isqrt, lcm, prod
from random import Random

from sympy import Matrix, Rational, eye, floor, zeros
from sympy.matrices.normalforms import hermite_normal_form


class PathSearch:
    def __init__(self, gram):
        self.gram = gram
        self.dimension = gram.rows
        assert self.dimension == gram.cols and gram == gram.T
        assert all(value.is_Integer for value in gram)
        assert all(gram[i, j] == 0 for i in range(gram.rows)
                   for j in range(gram.cols) if abs(i - j) > 1)
        assert gram.is_positive_definite

    @cache
    def inverse(self, left, right):
        return self.gram[left:right, left:right].inv()

    @cache
    def order(self, left, right):
        local = self.gram[left:right, left:right]
        augmented = self.gram[left:right, max(0, left-1):right+1]
        image = hermite_normal_form(augmented)
        return int(local.det()) // int(image.det())

    @cache
    def split(self, left, right, pivot):
        children = []
        period = 1
        for start, end in ((left, pivot), (pivot + 1, right)):
            if start == end:
                continue
            slope = self.inverse(start, end) * self.gram[start:end, pivot]
            period = lcm(period, *(int(value.q) for value in slope))
            children.append((start, end, slope))
        schur = 1 / self.inverse(left, right)[pivot-left, pivot-left]
        return period, schur, children

    @cache
    def plan(self, left, right):
        if left == right:
            return 0, None
        choices = []
        for pivot in range(left, right):
            period, _, _ = self.split(left, right, pivot)
            work = self.order(left, right) * period
            work += self.plan(left, pivot)[0] + self.plan(pivot+1, right)[0]
            choices.append((work, pivot))
        return min(choices)

    def solve(self, center):
        """Return two distinct witnesses, energies and actual residue scans."""
        dimension = self.dimension
        work = 0

        def translated(left, right, offset):
            integer = tuple(int(floor(v)) for v in offset)
            fractional = tuple(v - z for v, z in zip(offset, integer))
            return [(energy, tuple(v-z for v, z in zip(word, integer)))
                    for energy, word in table(left, right, fractional)]

        @cache
        def table(left, right, center):
            nonlocal work
            _, pivot = self.plan(left, right)
            period, schur, children = self.split(left, right, pivot)
            work += period
            pivot_center = center[pivot-left]
            best = {}
            for residue in range(period):
                below = int(floor((-pivot_center - residue) / period))
                for quotient in (below, below + 1):
                    value = residue + period * quotient
                    displacement = value + pivot_center
                    child_lists = []
                    for start, end, slope in children:
                        offset = [center[i-left] + slope[i-start]*displacement
                                  for i in range(start, end)]
                        child_lists.append(translated(start, end, offset))
                    for selection in product(*child_lists):
                        word = [value] * (right-left)
                        energy = schur * displacement**2
                        for (start, end, _), (part_cost, part) in zip(children, selection):
                            word[start-left:end-left] = part
                            energy += part_cost
                        best[tuple(word)] = energy
                    # Only the two best distinct full words can affect the output.
                    best = dict(sorted(best.items(), key=lambda item: (item[1], item[0]))[:2])
            return tuple(sorted((energy, word) for word, energy in best.items()))

        answer = translated(0, dimension, tuple(map(Rational, center)))
        return answer, work


def check_direct(gram, center, answer):
    center = Matrix(center)
    cap = answer[-1][0]
    inverse = gram.inv()
    ranges = []
    for i, value in enumerate(center):
        square = cap * inverse[i, i]
        bound = isqrt(int(square.p) // int(square.q)) + 1
        base = int(floor(-value))
        ranges.append(range(base-bound, base+bound+2))
    assert prod(map(len, ranges)) <= 500_000
    def energy(word):
        values = [x+c for x, c in zip(word, center)]
        return (sum(gram[i, i] * x*x for i, x in enumerate(values))
                + 2*sum(gram[i, i+1]*x*y
                        for i, (x, y) in enumerate(zip(values, values[1:]))))
    assert len({word for _, word in answer}) == 2
    assert all(energy(word) == score for score, word in answer)
    # Get the two smallest energies with multiplicity by physical word.
    assert nsmallest(2, map(energy, product(*ranges))) == [score for score, _ in answer]


def run():
    random = Random(20261207)
    count = 0
    for dim in range(1, 5):
        for trial in range(5):
            gram = zeros(dim)
            for i in range(dim-1):
                gram[i, i+1] = gram[i+1, i] = random.choice((-2, -1, 0, 1, 2))
            for i in range(dim):
                gram[i, i] = sum(abs(x) for x in gram.row(i)) + random.randint(1, 3)
            center = [Rational(random.randint(-5, 5), random.choice((2, 3, 5)))
                      for _ in range(dim)] if trial else [0]*dim
            solver = PathSearch(gram)
            answer, work = solver.solve(center)
            assert work == solver.plan(0, dim)[0]
            check_direct(gram, center, answer)
            count += 1
    print(f"{count} exact exhaustive comparisons in dimensions 1 through 4")

    dim = 8
    shear = 2**35 + 1
    basis = eye(dim)
    for i in range(dim-1):
        basis[i, i+1] = -shear
    gram = basis.T * basis
    shift = zeros(dim)
    for i in range(dim-1):
        shift[i+1, i] = 1
    shift[0, dim-1] = -1
    mark = basis.inv() * shift * basis
    assert all(value.is_Integer for value in mark)
    assert mark**dim == -eye(dim) and mark.T * gram * mark == gram
    solver = PathSearch(gram)
    answer, work = solver.solve([0]*dim)
    assert [energy for energy, _ in answer] == [0, 1]
    assert (basis * Matrix(answer[1][1])).norm() == 1
    assert work == dim == solver.plan(0, dim)[0]
    print(f"dimension {dim}, shear {shear}, squared minimum 1, {work} residue scans")

    dim = 7
    gram = 2*eye(dim)
    for i in range(dim-1):
        gram[i, i+1] = gram[i+1, i] = -1
    solver = PathSearch(gram)
    answer, work = solver.solve([0]*dim)
    assert [energy for energy, _ in answer] == [0, 2]
    assert work == solver.plan(0, dim)[0]
    print(f"A_{dim} squared minimum 2, {work} residue scans")


if __name__ == "__main__":
    run()
