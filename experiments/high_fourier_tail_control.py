"""Exact high Fourier moments on actual paired charts without word enumeration."""

from collections import Counter
from math import comb

from congruence_dither_anchors import SplitBall
from determinant_slack_profile import embeds
from flint import ctx, fmpq, fmpq_poly
from normalized_spectral_prefix_source import chart_fits
from spectral_chart_priority import InputCharts


class Tail:
    def __init__(self, data, power, exponent):
        self.data, self.power, self.exponent = data, power, exponent
        self.cy = data.cyclotomic
        degree = 2 * power
        self.nodes = range(degree + 1)
        self.axes = power + 1, power + 1, degree + 1
        self.index = [
            (a, b, c)
            for a in range(power + 1)
            for b in range(power + 1)
            for c in range(degree + 1)
        ]
        self.pos = {s: i for i, s in enumerate(self.index)}
        self.lagrange = []
        for t in self.nodes:
            f = fmpq_poly([1])
            for j in self.nodes:
                if j != t:
                    f = f * fmpq_poly([-j, 1]) / (t - j)
            self.lagrange.append(f)
        self.work = Counter()

    def eval(self, poly):
        # All compared values are real, irrespective of the probe exponent.
        return embeds(poly, self.data.n)[0]

    def sign(self, poly):
        if not poly:
            return 0
        v = self.eval(poly)
        assert v > 0 or v < 0
        return 1 if v > 0 else -1

    def conjugate(self, x):
        n = self.data.n
        return fmpq_poly([x[0]] + [-x[n - j] for j in range(1, n)])

    def powers(self, x, r):
        ans = [fmpq_poly([1])]
        for _ in range(r):
            ans.append(ans[-1] * x % self.cy)
        return ans

    def shifted(self, row, step, axis):
        if not step:
            return row
        products = self.powers(step, self.axes[axis] - 1)
        out = []
        for k in self.index:
            i = k[axis]
            total = fmpq_poly()
            for j in range(i + 1):
                key = k[:axis] + (j,) + k[axis + 1 :]
                cur = row[self.pos[key]]
                if cur:
                    total += comb(i, j) * cur * products[i - j] % self.cy
            out.append(total)
        return out

    def make_tape(self, fit, bridge, terminal):
        n = self.data.n
        roots = [fmpq_poly([0] * (self.exponent * j) + [1]) % self.cy for j in range(n)]
        library = []
        for t in self.nodes:
            readings = []
            for j in range(n + 1):
                readings.append(
                    sum(
                        (
                            (fit[i, j] + t * fit[i, n + 1 + j]) * roots[i]
                            for i in range(n)
                        ),
                        fmpq_poly(),
                    )
                )
            tape = [None] * (n + 1)
            tape[n] = {
                terminal: [fmpq_poly([1])] + [fmpq_poly()] * (len(self.index) - 1)
            }
            for site in range(n - 1, -1, -1):
                states = {}
                step = readings[site]
                for src, dest, digit, error in self.data.edges[site]:
                    if dest not in tape[site + 1] or (
                        site == self.data.layer and src != bridge
                    ):
                        continue
                    self.work["moment_arc_updates"] += 1
                    old = tape[site + 1][dest]
                    moved = self.shifted(old, step * digit, 0)
                    moved = self.shifted(moved, self.conjugate(step) * digit, 1)
                    moved = self.shifted(moved, fmpq_poly([error]), 2)
                    if src not in states:
                        states[src] = moved.copy()
                    else:
                        states[src] = [a + b for a, b in zip(states[src], moved)]
                tape[site] = states
            library.append((tape, readings))
        return library

    def weight(self, library, state, prefix, delta):
        answer = fmpq_poly()
        r = self.power
        dp = [delta**j for j in self.nodes]
        for (tape, readings), lagrange in zip(library, self.lagrange):
            row = tape[len(prefix)][state]
            aff = readings[-1] + sum(
                (j * a for j, a in zip(prefix, readings)), fmpq_poly()
            )
            alpha = self.powers(aff, r)
            beta = [self.conjugate(p) for p in alpha]
            target = []
            for c in self.nodes:
                moments = fmpq_poly()
                for a in range(r + 1):
                    for b in range(r + 1):
                        z = row[self.pos[a, b, c]]
                        if z:
                            moments += (
                                comb(r, a)
                                * comb(r, b)
                                * z
                                * alpha[r - a]
                                * beta[r - b]
                                % self.cy
                            )
                target.append(moments)
            for k in self.nodes:
                if lagrange[k]:
                    answer += lagrange[k] * sum(
                        (comb(k, c) * dp[k - c] * target[c] for c in range(k + 1)),
                        fmpq_poly(),
                    )
        return answer


def run():
    data = InputCharts(8, 337, 191, 6, 45)
    bank = chart_fits(data, set(), Counter())
    candidates = []
    certified_caps = {}
    for order in (1, 2):
        engine = Tail(data, order, 5)
        sources = []
        total = fmpq_poly()
        for _, _, fit, bridge, term, target, _ in bank:
            library = engine.make_tape(fit, bridge, term)
            w = engine.weight(library, (0, 0), (), -target)
            total += w
            if w:
                sources.append((library, bridge, target, w))
        lo, hi = 0, 64 * 32
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if engine.sign(fmpq_poly([20 * fmpq(mid, 64) ** order]) - total) >= 0:
                hi = mid
            else:
                lo = mid
        threshold = fmpq(hi, 64)
        assert engine.sign(fmpq_poly([20 * threshold**order]) - total) >= 0
        certified_caps[order] = threshold
        print(
            f"power={order}, root={engine.eval(total).str(13)}, cap={threshold}, "
            f"moment arcs={engine.work['moment_arc_updates']}",
            flush=True,
        )
        if order == 1:
            continue
        bound = fmpq_poly([threshold**order])
        routes = []
        for arcs in data.edges:
            options = {}
            for src, dest, digit, error in arcs:
                options.setdefault(src, []).append((dest, digit, error))
            routes.append(options)
        layer_width = Counter()
        for library, bridge, target, w in sources:
            if engine.sign(w - bound) < 0:
                continue
            active = [((0, 0), (), -target, w)]
            for i in range(data.n):
                nxt = []
                for state, prefix, delta, weight in active:
                    total_child = fmpq_poly()
                    for dest, digit, error in routes[i].get(state, ()):
                        if dest not in library[0][0][i + 1] or (
                            i == data.layer and state != bridge
                        ):
                            continue
                        child = prefix + (digit,)
                        shift = delta + error
                        mass = engine.weight(library, dest, child, shift)
                        engine.work["prefix_prices"] += 1
                        total_child += mass
                        if engine.sign(mass - bound) >= 0:
                            nxt.append((dest, child, shift, mass))
                    assert total_child == weight
                layer_width[i] += len(nxt)
                active = nxt
            for _, word, delta, _ in active:
                engine.work["leaf_checks"] += 1
                if delta == 0:
                    assert sum(d * a for d, a in zip(word, data.weights)) % data.p == 0
                    candidates.append(word)
        assert max(layer_width.values()) <= 20
        print(
            f"high tail physical output={len(candidates)}, max width={max(layer_width.values())}, "
            f"charged work={dict(engine.work)}",
            flush=True,
        )
    truth = {
        word
        for word in SplitBall(data.p, data.weights, data.grade).fiber(0, data.grade)
        if any(word)
    }
    assert set(candidates) == truth and len(truth) == 16
    for word in truth:
        assert sum(d * d for d in word) == data.grade
        selected = (
            sum(
                (d * fmpq_poly([0] * (5 * j) + [1]) for j, d in enumerate(word)),
                fmpq_poly(),
            )
            % data.cyclotomic
        )
        h = selected * engine.conjugate(selected) % data.cyclotomic
        assert engine.sign(h - fmpq_poly([certified_caps[2]])) > 0
        assert engine.sign(h - fmpq_poly([certified_caps[1]])) < 0
    print(
        "independent audit verified all 16 original words above the power-two cap "
        "and below the power-one cap"
    )


if __name__ == "__main__":
    ctx.prec = 224
    run()
