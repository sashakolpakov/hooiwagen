"""Compare input-driven chart priorities at actual rounded overflows."""

import argparse
from collections import Counter
from functools import cmp_to_key
from itertools import combinations

from congruence_dither_anchors import SplitBall
from determinant_slack_profile import (
    conjugate,
    embeds,
    exact_sqrt,
    gram,
    ideal_basis,
    lll_on_gram,
    mul_matrix,
    nearest_plane,
    vec,
    vector_poly,
)
from flint import ctx, fmpq, fmpq_mat, fmpq_poly
from overflow_difference_jets import ChildMoments
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_vector_source import polynomial_fit
from phase_allocation_slack_control import multiplied_ideal


def real_gram(matrix):
    n = matrix.nrows()
    return fmpq_poly(
        [
            sum((-1) ** (i + k >= n) * matrix[(i + k) % n, i] for i in range(n))
            / (2 * n)
            for k in range(n)
        ]
    )


class InputCharts:
    def __init__(self, n, p, omega, grade, cap, base=1, upgrade=2):
        self.n, self.p, self.omega, self.grade = n, p, omega, grade
        self.base, self.upgrade = base, upgrade
        self.cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
        self.weights = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
        self.scale, live, self.edges, _, self.width = first_overflow(
            self.weights, p, grade, cap
        )
        self.layer = max(range(1, n), key=lambda i: len(live[i]))
        self.terminals = tuple(terminal_targets(self.edges, p, self.scale))
        low = ChildMoments(n + 1, 2 * base)
        self.low_work = Counter()
        prefix = low.side(self.edges, self.layer, self.low_work)
        self.current = fmpq_poly()
        self.baseline = {}
        for terminal, target in self.terminals:
            suffix = low.side(self.edges, self.layer, self.low_work, terminal)
            for bridge in sorted(prefix.keys() & suffix.keys()):
                joint = low.product(prefix[bridge], low.shift(suffix[bridge], target))
                _, initial = polynomial_fit(joint, base, list(range(n)))
                mark = terminal, target, bridge
                self.baseline[mark] = real_gram(initial)
                self.current += self.baseline[mark]

    def norm_sq(self, polynomial):
        return self.cyclotomic.resultant(polynomial)

    def covered(self, polynomial):
        return self.norm_sq(polynomial) < (self.p * 2 ** (self.n // 2)) ** 2

    def decode_and_verify(self, upper):
        factor = mul_matrix(upper, self.cyclotomic).inv()
        metric = factor.transpose() * factor
        target = vec(fmpq(3, 4) * upper, self.n)
        lattice = ideal_basis(self.omega, self.p, self.n, real=True)
        profile = vector_poly(nearest_plane(lattice, metric, target))
        assert profile[0] == self.grade
        assert all(x > 0 for x in embeds(profile, self.n))
        assert all(x > 0 for x in embeds(upper - profile, self.n))
        assert (
            sum(
                int(a.p) * pow(self.omega, j, self.p)
                for j, a in enumerate(profile.coeffs())
            )
            % self.p
            == 0
        )
        return profile

    def physical_lift(self, h):
        cofactor = exact_sqrt(self.norm_sq(h)) / self.p
        assert cofactor.q == 1
        c = int(cofactor.p)
        # The two measured fixtures have only the dyadic cofactor, whose
        # conjugation-fixed valuation is forced by the recovered profile.
        assert c & (c - 1) == 0
        a = fmpq_poly([1, -1]) ** (c.bit_length() - 1) % self.cyclotomic
        original = ideal_basis(self.omega, self.p, self.n)
        ideal = multiplied_ideal(original, [a], self.cyclotomic)
        assert abs(ideal.det()) == self.p * c
        weighted = mul_matrix(h, self.cyclotomic).inv()
        reduced = lll_on_gram(ideal, weighted)
        assert gram(reduced, weighted) == fmpq_mat(
            [[int(i == j) for j in range(self.n)] for i in range(self.n)]
        )
        root = vector_poly(fmpq_mat([[reduced[j, 0]] for j in range(self.n)]))
        assert (root * conjugate(root, self.n)) % self.cyclotomic == h
        return root, c


class Pricing:
    def __init__(self, chart_input):
        self.data = chart_input
        self.backend = ChildMoments(self.data.n + 1, 2 * self.data.upgrade)
        self.usage = Counter()
        self.prefix = None
        self.trailing_cache = {}
        self.improvement_cache = {}

    def trailing(self, terminal):
        if terminal not in self.trailing_cache:
            self.usage["terminals"] += 1
            self.trailing_cache[terminal] = self.backend.side(
                self.data.edges, self.data.layer, self.usage, terminal
            )
        return self.trailing_cache[terminal]

    def improvement(self, mark):
        if mark in self.improvement_cache:
            return self.improvement_cache[mark]
        if self.prefix is None:
            self.prefix = self.backend.side(
                self.data.edges, self.data.layer, self.usage
            )
        terminal, target, bridge = mark
        right = self.trailing(terminal)
        joint = self.backend.product(
            self.prefix[bridge], self.backend.shift(right[bridge], target)
        )
        _, refined = polynomial_fit(joint, self.data.upgrade, list(range(self.data.n)))
        self.usage["previewed_charts"] += 1
        drop = self.data.baseline[mark] - real_gram(refined)
        # Every drop is an exact Hermitian Schur decrease. Arb independently
        # checks the strict-positive embeddings on nonzero drops in this replay.
        assert not drop or all(value > 0 for value in embeds(drop, self.data.n))
        self.improvement_cache[mark] = drop
        return drop


def priority(data, method):
    prices = Pricing(data)
    pool = {key for key, mat in data.baseline.items() if mat}
    bought = []
    past = [data.current]
    visited = {}
    while pool and not data.covered(past[-1]):
        w = past[-1]
        if method == "trace ceiling":
            choice = min(pool, key=lambda k: (-data.baseline[k][0], k))
        elif method == "spectral ceiling":
            choice = min(pool, key=lambda k: (data.norm_sq(w - data.baseline[k]), k))
        elif method == "trace preview":
            choice = min(pool, key=lambda k: (-prices.improvement(k)[0], k))
        else:
            queue = sorted(
                (
                    data.norm_sq(
                        w - (visited[key] if key in visited else data.baseline[key])
                    ),
                    key,
                )
                for key in pool
            )
            best = None
            for lower, key in queue:
                if best is not None and (lower, key) >= best:
                    break
                if key not in visited:
                    visited[key] = prices.improvement(key)
                actual = data.norm_sq(w - visited[key])
                if best is None or (actual, key) < best:
                    best = actual, key
            choice = best[1]
        delta = prices.improvement(choice)
        bought.append(choice)
        pool.remove(choice)
        past.append(w - delta)
    return bought, past, dict(prices.usage)


def directional_budgets(data):
    prices = Pricing(data)
    roots = [key for key, value in data.baseline.items() if value]
    baseline_spectra = {key: embeds(data.baseline[key], data.n) for key in roots}
    drops = {}
    fitted_spectra = {}
    for budget in range(1, len(roots) + 1):
        union = set()
        for place in range(data.n // 2):

            def compare(a, b, place=place):
                first = fitted_spectra.get(a, baseline_spectra[a])[place]
                second = fitted_spectra.get(b, baseline_spectra[b])[place]
                if first > second:
                    return -1
                if first < second:
                    return 1
                assert drops.get(a, data.baseline[a]) == drops.get(b, data.baseline[b])
                return (a > b) - (a < b)

            while True:
                active = sorted(roots, key=cmp_to_key(compare))[:budget]
                unresolved = next((key for key in active if key not in drops), None)
                if unresolved is None:
                    union.update(active)
                    break
                drops[unresolved] = prices.improvement(unresolved)
                fitted_spectra[unresolved] = embeds(drops[unresolved], data.n)
        w = data.current - sum((drops[k] for k in union), fmpq_poly())
        if data.covered(w):
            print(
                f"directional budgets budget={budget}, committed={len(union)}, "
                f"previews={prices.usage['previewed_charts']}, "
                f"arc updates={prices.usage['child_moment_updates']}, "
                f"det/p={float(exact_sqrt(data.norm_sq(w)) / data.p):.8f}"
            )
            return data.decode_and_verify(w)
    return None


def audit_minimum_chart_budget(data, drops):
    for size in range(1, 4):
        for ks in combinations(drops, size):
            w = data.current - sum((drops[k] for k in ks), fmpq_poly())
            if data.covered(w):
                return size
    return None


def run(case, base, upgrade):
    data = InputCharts(*case, base, upgrade)
    good = []
    print(
        f"case={case}; width={data.width}, charts={len(data.baseline)}, initial price={data.low_work}"
    )
    print(
        f"initial trace mean={float(data.current[0]):.6f}, norm/p="
        f"{float(exact_sqrt(data.norm_sq(data.current)) / data.p):.6f}"
    )
    for name in (
        "trace ceiling",
        "spectral ceiling",
        "trace preview",
        "determinant lazy",
    ):
        used, values, work = priority(data, name)
        cert = data.covered(values[-1])
        if cert:
            good.append(data.decode_and_verify(values[-1]))
        print(
            f"{name:19s} commits={len(used)}, previews={work.get('previewed_charts', 0)}, "
            f"arc updates={work.get('child_moment_updates', 0)}, "
            f"det/p={float(exact_sqrt(data.norm_sq(values[-1])) / data.p):.8f}, "
            f"mean={float(values[-1][0]):.8f}, found={cert}"
        )
        if data.n == 8:
            print(
                "  sequence=",
                [round(float(exact_sqrt(data.norm_sq(w)) / data.p), 6) for w in values],
            )
    if good:
        profile = directional_budgets(data)
        if profile is not None:
            good.append(profile)
        if data.n == 8:
            audit = Pricing(data)
            drops = {
                key: audit.improvement(key)
                for key in data.baseline
                if data.baseline[key]
            }
            print(
                f"post-run exact common-plan budget={audit_minimum_chart_budget(data, drops)}"
            )
    if good:
        # Independent shell verification follows all chart selections.
        truth = {
            word
            for word in SplitBall(data.p, data.weights, data.grade).fiber(0, data.grade)
            if any(word)
        }
        assert len(truth) == 2 * data.n
        assert all(sum(d * d for d in word) == data.grade for word in truth)
        profiles = set()
        for word in truth:
            coeff = fmpq_poly(list(word))
            adjoint = fmpq_poly(
                [coeff[0]] + [-coeff[data.n - j] for j in range(1, data.n)]
            )
            profiles.add(tuple((coeff * adjoint % data.cyclotomic).coeffs()))
        assert profiles == {tuple(h.coeffs()) for h in good}
        native, cofactor = data.physical_lift(good[0])
        expected = set()
        for k in range(2 * data.n):
            moved = native * fmpq_poly([0] * k + [1]) % data.cyclotomic
            expected.add(tuple(int(moved[j].p) for j in range(data.n)))
        assert expected == truth
        print(
            f"verified all {len(truth)} physical words, unique profile={good[0].coeffs()}"
        )
        print(
            f"cofactor {cofactor} forces one allocation, recovered native word={native.coeffs()}"
        )


if __name__ == "__main__":
    ctx.prec = 230
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=int, nargs="?", default=0)
    parser.add_argument("--base", type=int, default=1)
    parser.add_argument("--upgrade", type=int, default=2)
    args = parser.parse_args()
    cases = [(8, 337, 191, 6, 45), (16, 1153, 286, 4, 100), (16, 47809, 0, 8, 300)]
    for k in range(1, len(cases)):
        n, p, _, e, cap = cases[k]
        root = next(r for r in range(2, p) if pow(r, n, p) == p - 1)
        cases[k] = n, p, root, e, cap
    run(cases[args.case], args.base, args.upgrade)
