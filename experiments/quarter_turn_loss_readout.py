"""Recover exact Gaussian-pivot candidates from a one-source Fourier loss."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import isqrt

import numpy as np
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import acb, arb, ctx
from raw_deficit_escape import grade_graph, raw_target_count


def canonical(t, p):
    return min(t % p, -t % p)


def loss_terms(fit, p):
    terms = defaultdict(Fraction, {0: Fraction(1)})
    for a, x in fit.items():
        terms[a] -= 2 * x
        for b, y in fit.items():
            terms[canonical(a + b, p)] += x * y / 2
            terms[canonical(a - b, p)] += x * y / 2
    return {t: x for t, x in terms.items() if x}


class Tape:
    def __init__(self, powers, p, half_cap, work):
        self.powers, self.p, self.cap, self.work = powers, p, half_cap, work
        self.phases = {}
        self.suffix_sums = {}

    def phase(self, frequency):
        k = frequency % self.p
        if k not in self.phases:
            self.phases[k] = acb(0, 2 * arb.pi() * k / self.p).exp()
        return self.phases[k]

    def tail(self, t, site, cap):
        if site == len(self.powers):
            return acb(1)
        key = t, site, cap
        if key in self.suffix_sums:
            return self.suffix_sums[key]
        total = acb(0)
        radius = isqrt(cap)
        for d in range(-radius, radius + 1):
            self.work["phase transitions"] += 1
            total += self.phase(t * self.powers[site] * d % self.p) * self.tail(
                t, site + 1, cap - d * d
            )
        self.suffix_sums[key] = total
        return total

    def moment(self, t, shift, site=0, cap=None):
        tail = self.tail(t, site, self.cap if cap is None else cap)
        return (self.phase(t * shift % self.p) * tail).real

    def fit(self, quarter, shift, degree):
        p = self.p
        types = sorted(
            {
                tuple(sorted((canonical(t, p), canonical(t * quarter, p))))
                for t in range(1, min(degree, p - 1) + 1)
            }
        )
        mass = self.moment(0, shift)

        @cache
        def moment(t):
            return float((self.moment(t, shift) / mass).mid())

        def cross(a, b):
            return (moment(canonical(a + b, p)) + moment(canonical(a - b, p))) / 2

        rhs = [moment(a) - moment(b) for a, b in types]
        gram = np.array(
            [
                [
                    cross(a, c) + cross(b, d) - cross(a, d) - cross(b, c)
                    for c, d in types
                ]
                for a, b in types
            ]
        )
        coeff = np.linalg.lstsq(gram, rhs, rcond=1e-10)[0]
        fit = defaultdict(Fraction)
        for z, (a, b) in zip(coeff, types, strict=True):
            q = Fraction(float(z)).limit_denominator(1 << 20)
            fit[a] += q
            fit[b] -= q
        return loss_terms(fit, p)

    def candidates(self, terms, shift):
        weights = [(t, arb(q.numerator) / q.denominator) for t, q in terms.items()]

        def total(site, left, value):
            self.work["loss prices"] += 1
            return sum(
                (a * self.moment(t, value, site, left) for t, a in weights), arb(0)
            )

        def descend(site, left, value, prefix):
            if total(site, left, value).upper() < 1:
                return
            if site == len(self.powers):
                yield prefix, (value - shift) % self.p, self.cap - left
                return
            radius = isqrt(left)
            for d in range(-radius, radius + 1):
                yield from descend(
                    site + 1,
                    left - d * d,
                    (value + d * self.powers[site]) % self.p,
                    (*prefix, d),
                )

        return total(0, self.cap, shift), descend(0, self.cap, shift, ())


def solve(n, p, omega, degree, width):
    powers = tuple(pow(omega, j, p) for j in range(n))
    m, work = n // 2, Counter()
    i = powers[m]
    assert i * i % p == p - 1
    cap = min(map(energy, native_rows(p, powers)))
    tape = Tape(powers[1:m], p, cap // 2, work)
    centered = tuple((x + p // 2) % p - p // 2 for x in powers[1:m])

    @cache
    def graph(grade):
        return grade_graph(centered, grade)

    @cache
    def lift(y, upper):
        for e in range(upper + 1):
            H = max(map(abs, centered), default=0) * e
            for j in range((-H - y + p - 1) // p, (H - y) // p + 1):
                count, word, stat = raw_target_count(
                    graph(e), 0, e, y + p * j, width, 4
                )
                work["named exact targets"] += 1
                if count is None:
                    raise RuntimeError("the named readout exceeded its certified width")
                work["named hull arcs"] += stat["initial hull arcs"]
                work["named propagation arcs"] += stat["propagation arcs"]
                work["named exact transitions"] += stat["exact transitions"]
                if word is not None:
                    assert energy(word) == e and dot(word, centered) % p == y
                    return word
        return None

    best, best_grade = None, cap
    root_bounds = []
    for a in range(-isqrt(cap), isqrt(cap) + 1):
        h = isqrt(cap - a * a)
        for b in range(-h, h + 1):
            g = a * a + b * b
            if not g or g > best_grade or (a, b) < (-a, -b):
                continue
            c = (a + i * b) % p
            s = c * pow(1 + i, -1, p) % p
            terms = tape.fit(-i, s, degree)
            mass, records = tape.candidates(terms, s)
            root_bounds.append(round(float(mass.upper()), 3))
            for u, x, cost in records:
                work["physical half leaves"] += 1
                remaining = min(tape.cap, best_grade - g - cost)
                if remaining < 0:
                    continue
                for side, key in enumerate((i * (x + c) % p, (-i * x - c) % p)):
                    v = lift(key, remaining)
                    if v is None:
                        continue
                    f = (a, *u, b, *v) if side == 0 else (a, *v, b, *u)
                    assert dot(f, powers) % p == 0 and energy(f) == cost + energy(v) + g
                    if best is None or energy(f) < best_grade:
                        best_grade, best = energy(f), f
    assert best is not None
    natives = {
        f for f in SplitBall(p, powers, best_grade).fiber(0, best_grade) if any(f)
    }
    assert best in natives and all(energy(f) == best_grade for f in natives)
    print(
        f"p={p} initial={cap} minimum={best_grade} loss_upper_display={root_bounds} word={best} work={dict(work)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=("113", "337", "641"), default="113")
    parser.add_argument("--degree", type=int, default=8)
    parser.add_argument("--named-width", type=int, default=8192)
    args = parser.parse_args()
    if args.degree < 1 or args.named_width < 1:
        parser.error("degree and named width must both be positive")
    ctx.prec = 160
    fixture = {"113": (8, 113, 35), "337": (8, 337, 191), "641": (16, 641, 160)}[
        args.fixture
    ]
    solve(*fixture, args.degree, args.named_width)
