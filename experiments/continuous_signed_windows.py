"""Exact two-dimensional global-layer fan replay; standard library only.

Run: python3 experiments/continuous_signed_windows.py
Balanced interval DPs retain one canonical maximum per exact energy/score/mark
state.  Each whole tree height refines ONE common angular fan.  A final union
layer compares the accepted states.  This tiny replay charges every join and
comparison; it makes no worst-case bound on the fan size.
"""
from dataclasses import dataclass, replace
from functools import cmp_to_key
from itertools import combinations
from math import gcd, isqrt
from time import perf_counter


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return a[0]*b[1] - a[1]*b[0]


def ray(v):
    common = gcd(abs(v[0]), abs(v[1]))
    assert common
    return v[0]//common, v[1]//common


def angular_compare(a, b):
    half = lambda v: 0 if v[1] > 0 or (v[1] == 0 and v[0] > 0) else 1
    if half(a) != half(b):
        return -1 if half(a) < half(b) else 1
    value = cross(a, b)
    return -1 if value > 0 else 1 if value < 0 else 0


def ordered(rays):
    return sorted(set(rays), key=cmp_to_key(angular_compare))


def inside(u, v, c):
    # Cardinal axes are always present, so every sector is narrower than pi.
    return cross(u, c) > 0 and cross(c, v) > 0


def cells(rays):
    for i, u in enumerate(rays):
        v = rays[(i+1) % len(rays)]
        yield ("ray", u), u
        yield ("sector", u, v), ray((u[0]+v[0], u[1]+v[1]))


def locate(rays, c):
    c = ray(c)
    for cell, _ in cells(rays):
        if cell[0] == "ray" and cell[1] == c:
            return cell
        if cell[0] == "sector" and inside(cell[1], cell[2], c):
            return cell
    raise AssertionError("missing fan cell")


@dataclass(frozen=True)
class Path:
    word: tuple
    label: tuple


@dataclass(frozen=True)
class Problem:
    digits: tuple
    rows: tuple
    weights: tuple
    bound: int
    mask: tuple
    ell: int
    modulus: int
    evaluation: tuple
    kappas: object = None
    score: object = None

    def accepted(self, state):
        _, score, mark = state
        return (self.score is None or score == self.score) and (self.ell == 1 or mark != 0)

    def native(self, word):
        return any(word) and dot(self.evaluation, word) % self.modulus == 0


class FanDP:
    def __init__(self, problem):
        self.problem, self.cache = problem, {}
        self.cost = {"scalar_nodes": 0, "joins": 0, "comparisons": 0,
                     "fan_pair_tests": 0, "unit_repairs": 0, "unit_attempts": 0}
        self.heights, self.children = {}, {}

        def tree(left, right):
            node = (left, right)
            if right-left == 1:
                height = 0
            else:
                middle = (left+right)//2
                a, ha = tree(left, middle)
                b, hb = tree(middle, right)
                self.children[node] = a, b
                height = 1+max(ha, hb)
            self.heights.setdefault(height, []).append(node)
            return node, height
        self.root, _ = tree(0, len(problem.digits))
        if problem.kappas is not None:
            assert all(problem.rows[g][i] % problem.modulus ==
                       problem.kappas[g]*problem.evaluation[i] % problem.modulus
                       for g in range(2) for i in range(len(problem.digits)))

    def best(self, paths, c):
        self.cost["comparisons"] += max(0, len(paths)-1)
        return min(paths, key=lambda path: (-dot(c, path.label), path.word))

    def candidates(self, node, c):
        P = self.problem
        if node is None:
            points = [point for state, point in self.scalar(self.root, c).items()
                      if P.accepted(state)]
            return {None: points} if points else {}
        left, right = node
        if right-left == 1:
            result = {}
            for digit in P.digits[left]:
                if digit*digit <= P.bound:
                    state = digit*digit, P.weights[left]*digit, P.mask[left]*digit % P.ell
                    result.setdefault(state, []).append(Path(
                        (digit,), tuple(row[left]*digit for row in P.rows)))
            return result
        a, b = self.children[node]
        result = {}
        for sa, pa in self.scalar(a, c).items():
            for sb, pb in self.scalar(b, c).items():
                self.cost["joins"] += 1
                if sa[0]+sb[0] <= P.bound:
                    state = sa[0]+sb[0], sa[1]+sb[1], (sa[2]+sb[2]) % P.ell
                    point = Path(pa.word+pb.word, tuple(x+y for x, y in zip(pa.label, pb.label)))
                    result.setdefault(state, []).append(point)
        return result

    def scalar(self, node, c):
        key = node, c
        if key not in self.cache:
            self.cost["scalar_nodes"] += 1
            self.cache[key] = {state: self.best(points, c)
                               for state, points in self.candidates(node, c).items()}
        return self.cache[key]

    def unit(self, c):
        P = self.problem
        return P.kappas is None or dot(c, P.kappas) % P.modulus != 0

    def representative(self, cell, usual):
        if cell[0] == "ray" or self.unit(usual):
            return usual
        P = self.problem
        index = next(i for i in range(2) if P.kappas[i] % P.modulus)
        scale = 1
        while True:
            self.cost["unit_attempts"] += 1
            candidate = tuple(P.modulus*scale*usual[j]+int(j == index) for j in range(2))
            if inside(cell[1], cell[2], candidate):
                assert self.unit(candidate)
                self.cost["unit_repairs"] += 1
                return candidate
            scale *= 2

    def acquire(self):
        rays, history = ordered(((1, 0), (0, 1), (-1, 0), (0, -1))), []
        layers = [self.heights[h] for h in sorted(self.heights)] + [[None]]
        for nodes in layers:
            additions = set()
            for cell, c in cells(rays):
                if cell[0] == "ray":
                    continue
                for node in nodes:
                    for points in self.candidates(node, c).values():
                        for first, second in combinations(points, 2):
                            self.cost["fan_pair_tests"] += 1
                            difference = tuple(a-b for a, b in zip(first.label, second.label))
                            if difference == (0, 0):
                                continue
                            normal = ray((-difference[1], difference[0]))
                            for candidate in (normal, (-normal[0], -normal[1])):
                                if inside(cell[1], cell[2], candidate):
                                    additions.add(candidate)
            # One batch refinement shared by all intervals/states at this height.
            rays = ordered(rays+list(additions))
            history.append(len(rays))
        answers = {}
        for cell, usual in cells(rays):
            c = self.representative(cell, usual)
            points = self.candidates(None, c).get(None, [])
            answers[cell] = (c, self.best(points, c) if points else None)
        return rays, answers, history


def reference(problem, nodes):
    """Independent full path enumeration; never called during acquisition."""
    result = {}
    for left, right in nodes:
        groups = {}

        def rec(i, word, energy, score, mark):
            if i == right:
                state = energy, score, mark
                label = tuple(sum(row[j]*word[j-left] for j in range(left, right))
                              for row in problem.rows)
                groups.setdefault(state, []).append(Path(word, label))
            else:
                for digit in problem.digits[i]:
                    if energy+digit*digit <= problem.bound:
                        rec(i+1, word+(digit,), energy+digit*digit,
                            score+problem.weights[i]*digit,
                            (mark+problem.mask[i]*digit) % problem.ell)
        rec(left, (), 0, 0, 0)
        result[(left, right)] = groups
    return result


def audit(dp, rays, answers):
    P = dp.problem
    raw = reference(P, [node for nodes in dp.heights.values() for node in nodes])
    goals = [point for state, points in raw[dp.root].items() if P.accepted(state)
             for point in points]
    # This reference fan includes ALL path comparisons, not just retained paths.
    check_rays = set(((1, 0), (0, 1), (-1, 0), (0, -1)))
    families = [points for groups in raw.values() for points in groups.values()] + [goals]
    for points in families:
        for first, second in combinations(points, 2):
            d = tuple(a-b for a, b in zip(first.label, second.label))
            if d != (0, 0):
                r = ray((-d[1], d[0]))
                check_rays.update((r, (-r[0], -r[1])))
    checks = ties = state_checks = 0
    for _, c in cells(ordered(check_rays)):
        expected = min(goals, key=lambda point: (-dot(c, point.label), point.word))
        representative, actual = answers[locate(rays, c)]
        assert actual == expected
        for groups in raw.values():
            for points in groups.values():
                at_c = min(points, key=lambda point: (-dot(c, point.label), point.word))
                at_rep = min(points, key=lambda point: (-dot(representative, point.label), point.word))
                assert at_c == at_rep
                state_checks += 1
        ties += sum(dot(c, point.label) == dot(c, expected.label) for point in goals) > 1
        checks += 1
    original = [point for points in raw[dp.root].values() for point in points]
    original_minimum = min(dot(point.word, point.word) for point in original
                           if P.native(point.word))
    return goals, checks, ties, original_minimum, state_checks


def main():
    started = perf_counter()
    n, p, root, B = 4, 17, 2, 5
    evaluation = tuple(pow(root, i, p) for i in range(n))
    kappas = (1, 2)
    rows = tuple(tuple((k*a+p//2) % p-p//2 for a in evaluation) for k in kappas)
    digits = tuple(tuple(range(-isqrt(B), isqrt(B)+1)) for _ in range(n))
    P = Problem(digits, rows, (1, 2, 1, 5), B, (0, 0, 1, 0), 3, p, evaluation, kappas)
    dp = FanDP(P)
    rays, answers, history = dp.acquire()
    acquisition_cost = dict(dp.cost)
    goals, checks, ties, original_minimum, state_checks = audit(dp, rays, answers)
    axis = [answers[("ray", c)][1] for c in ((1, 0), (-1, 0), (0, 1), (0, -1))]
    assert not any(P.native(point.word) for point in axis)
    hits = [(c, point) for c, point in answers.values()
            if point is not None and dp.unit(c) and P.native(point.word)]
    assert hits
    minimum = min(dot(point.word, point.word) for point in goals if P.native(point.word))
    c, point = min(hits, key=lambda item: (dot(item[1].word, item[1].word),
                                         abs(item[0][0])+abs(item[0][1]),
                                         item[1].word, item[0]))
    assert dot(point.word, point.word) == minimum == original_minimum == 5
    print(f"PASS global 2D fan: rays per balanced height/union={history}")
    print(f"  {len(rays)} chambers + {len(rays)} boundary rays; {checks} independent cells; {ties} ties")
    print(f"  cost={acquisition_cost}; reference paths={len(goals)}")
    print(f"  {state_checks} independent interval/state comparisons")
    print(f"  all four axes miss; mixed direction {c} returns {point.word}, native minimum={minimum}")
    scored = FanDP(replace(P, mask=(1, 2, 0, 0), ell=5, score=-3))
    srays, sanswers, _ = scored.acquire()
    _, schecks, sties, _, _ = audit(scored, srays, sanswers)
    print(f"PASS exact score -3 / F5-mark control: {schecks} cells, {sties} boundary ties")
    print(f"  runtime {perf_counter()-started:.3f}s")


if __name__ == "__main__":
    main()
