"""Exact native translated-phase and all-exponent controls. Requires python-flint."""

import json
from collections import deque
from copy import copy
from itertools import product
from math import isqrt
from flint import fmpz_mat
from native_phase_depth_period import ring_inverse, supplier
from cm_reflection_tower import automorphism
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_torus_arithmetic import multiply


def monomial(degree, exponent):
    quotient, position = divmod(exponent, degree)
    coefficients = [0] * degree
    coefficients[position] = -1 if quotient % 2 else 1
    return tuple(coefficients)


def combine(*terms):
    coefficients = [0] * len(terms[0][1])
    for weight, word in terms:
        for index, value in enumerate(word):
            coefficients[index] += weight * value
    return tuple(coefficients)


def reduce_mod(word, modulus):
    return tuple(value % modulus for value in word)


def add(a, b):
    return combine((1, a), (1, b))


def sub(a, b):
    return combine((1, a), (-1, b))


def scale(c, word):
    return tuple(c * z for z in word)


def mulmod(a, b, modulus):
    return reduce_mod(multiply(a, b), modulus)


def invmod(a, modulus):
    return tuple(ring_inverse(a, modulus))


def power(x, e, modulus=None):
    result = monomial(len(x), 0)
    while e:
        if e % 2:
            result = multiply(result, x)
            if modulus:
                result = reduce_mod(result, modulus)
        e //= 2
        if e:
            x = multiply(x, x)
            if modulus:
                x = reduce_mod(x, modulus)
    return result


def divide_w(word, steps):
    """Exact division of an integral representative by 1-Z."""
    for _ in range(steps):
        twice = word[0] - sum(word[1:])
        if twice % 2:
            raise ValueError("not divisible by 1-Z")
        result = [twice // 2]
        for digit in word[1:]:
            result.append(result[-1] + digit)
        word = tuple(result)
    return word


def valuation(word, cap):
    if not any(word):
        return cap
    d = len(word)
    exponent = min((abs(x) & -abs(x)).bit_length() - 1 for x in word if x)
    bits = sum(((x >> exponent) & 1) << i for i, x in enumerate(word))
    order = d * exponent
    while bits.bit_count() % 2 == 0:
        quotient = 0
        while bits:
            index = bits.bit_length() - 2
            quotient ^= 1 << index
            bits ^= 3 << index
        bits = quotient
        order += 1
    return min(cap, order)


def centered(x, modulus):
    return (x + modulus // 2) % modulus - modulus // 2


class AngularChart:
    def __init__(self, n, p, omega, bound):
        assert n >= 16 and n & (n - 1) == 0 and pow(omega, n, p) == p - 1
        self.n, self.d = n, n // 4
        self.p, self.omega, self.bound = p, omega, bound
        self.t = 1 << isqrt(16 * bound).bit_length()
        self.Y = 2 * isqrt(bound) * sum(self.t**j for j in range(4))
        self.T = 1 << (4 * self.Y).bit_length()
        self.D = 1 << (4 * (self.T + 1) * self.Y).bit_length()
        self.k = 2 * (self.D.bit_length() - 1) + 1
        self.mod = 1 << self.k
        self.one = monomial(self.d, 0)
        self.I = monomial(self.d, self.d // 2)
        self.G = add(scale(self.T, self.one), self.I)
        self.W = sub(self.one, monomial(self.d, 1))
        self.V = tuple(x // 2 for x in power(self.W, self.d))
        assert scale(2, self.V) == power(self.W, self.d)
        self.factor = {
            j: divide_w(sub(self.one, monomial(self.d, j)), j & -j) for j in (3, 4)
        }
        self.U = combine(*[((-self.t) ** j, monomial(n, -1 - j)) for j in range(4)])
        mult = fmpz_mat([multiply(self.U, monomial(n, j)) for j in range(n)])
        self.q0 = p * abs(int(mult.det()))
        center = fmpz_mat([scale(self.q0, monomial(n, 0))]) * mult.inv()
        assert all(z.denominator == 1 for z in center.entries())
        self.C = tuple(int(z) for z in center.entries())
        assert multiply(self.U, self.C) == scale(self.q0, monomial(n, 0))
        seed = combine(
            *[(g, monomial(n, pow(5, h, 2 * n))) for h, g in enumerate(self.G)]
        )
        offset = list(mulmod(invmod(self.U, self.mod), seed, self.mod))
        offset[0] += self.mod * (-evaluate(offset, omega, p) * pow(self.mod, -1, p) % p)
        self.s0 = tuple(offset)
        assert evaluate(self.C, omega, p) == evaluate(self.s0, omega, p) == 0
        self.digit_inverse = fmpz_mat(
            [
                [
                    z
                    for j in range(4)
                    for z in self.skew_cycle(monomial(n, site - 1 - j))
                ]
                for site in range(n)
            ]
        ).inv()

    def cycle(self, word):
        return tuple(
            sum(a * b for a, b in zip(word, monomial(self.n, pow(5, h, 2 * self.n))))
            for h in range(self.d)
        )

    def skew_cycle(self, word):
        return self.cycle(sub(word, automorphism(word, -1)))

    def tagged(self, f):
        return add(self.G, scale(self.D, self.skew_cycle(multiply(self.U, f))))

    def transformed(self, x, e3, e4):
        c, u = divmod(e3 + 4 * e4, self.d)
        out = power(self.W, u, self.mod)
        for unit, exponent in ((self.V, c), (self.factor[3], e3), (self.factor[4], e4)):
            out = mulmod(out, power(unit, exponent, self.mod), self.mod)
        return mulmod(out, x, self.mod)

    def physical_phase(self, f, e3, e4):
        c, u = divmod(e3 + 4 * e4, self.d)
        assert evaluate(f, self.omega, self.p) == 0
        level = 1 << (c + self.k + 1)
        mod = level * level
        shifted = add(self.C, scale(level, add(self.s0, scale(self.D, f))))
        assert evaluate(shifted, self.omega, self.p) == 0
        phase = mulmod(
            multiply(shifted, automorphism(self.C, -1)),
            invmod(multiply(self.C, automorphism(shifted, -1)), mod),
            mod,
        )
        one = monomial(self.n, 0)
        for j, count in ((3, e3), (4, e4)):
            auto = pow(5, j, 2 * self.n)
            for _ in range(count):
                image = automorphism(phase, auto)
                phase = mulmod(phase, sub(scale(2, one), image), mod)
        divisor = level << c
        diff = sub(phase, one)
        assert all(z % divisor == 0 for z in diff)
        full = reduce_mod(scale(self.q0, tuple(z // divisor for z in diff)), self.mod)
        if c >= self.k:
            assert not any(full[::2])
        result = reduce_mod(self.cycle(full), self.mod)
        assert result == self.transformed(self.tagged(f), e3, e4)
        assert valuation(result, self.d * self.k) == u
        return result

    def exponent_member(self, b, x, projective=False):
        """Sift the two free exponent directions, preserving the full residual modulus."""
        cap = self.d * self.k
        u = valuation(b, cap)
        if u >= self.d:
            return False
        target = mulmod(divide_w(b, u), invmod(x, self.mod), self.mod)
        t3inv = invmod(self.factor[3], self.mod)
        target = mulmod(target, power(t3inv, u, self.mod), self.mod)
        # e3 = d*c - 4*e4 + u. Finite periods permit nonnegative exponents.
        generators = [
            mulmod(self.V, power(self.factor[3], self.d, self.mod), self.mod),
            mulmod(self.factor[4], power(t3inv, 4, self.mod), self.mod),
        ]
        if projective:
            generators.extend([scale(-1, self.one), scale(5, self.one)])
        precision = cap - u
        for j in range(1, precision):
            target_depth = valuation(sub(target, self.one), precision)
            if target_depth == precision:
                return True
            assert target_depth >= j
            odd = [valuation(sub(g, self.one), precision) == j for g in generators]
            pivot = next((i for i, bit in enumerate(odd) if bit), None)
            if pivot is None:
                if target_depth == j:
                    return False
                continue
            generator = generators[pivot]
            if target_depth == j:
                target = mulmod(target, generator, self.mod)
            for i in range(len(generators)):
                if i != pivot and odd[i]:
                    generators[i] = mulmod(generators[i], generator, self.mod)
            generators[pivot] = mulmod(generator, generator, self.mod)
        return valuation(sub(target, self.one), precision) == precision

    def unpack(self, mix, phase):
        if phase:
            cy = tuple(-centered(z, self.T) for z in mix)
            dy = tuple((z + c) // self.T for z, c in zip(mix, cy))
        else:
            dy = tuple(centered(z, self.T) for z in mix)
            cy = tuple((z - d) // self.T for z, d in zip(mix, dy))
        if max(abs(z) for z in (*cy, *dy)) > 2 * self.Y:
            return None
        twice_y = add(cy, multiply(self.I, dy))
        if any(z % 2 for z in twice_y):
            return None
        rest = tuple(z // 2 for z in twice_y)
        digits = []
        for _ in range(4):
            digit = tuple(centered(z, self.t) for z in rest)
            digits.extend(digit)
            rest = tuple((z - x) // (-self.t) for z, x in zip(rest, digit))
        if any(rest):
            return None
        solution = fmpz_mat([digits]) * self.digit_inverse
        if any(v.denominator != 1 for v in solution.entries()):
            return None
        word = tuple(int(v) for v in solution.entries())
        if 0 < energy(word) <= self.bound and evaluate(word, self.omega, self.p) == 0:
            return word
        return None

    def decode_phase(self, b, projective=False):
        u = valuation(b, self.d * self.k)
        if u >= self.d:
            return set()
        mod = self.D**2
        unit = divide_w(b, u)
        psi = mulmod(unit, invmod(automorphism(unit, -1), mod), mod)
        psi = mulmod(psi, automorphism(self.G, -1), mod)
        psi = mulmod(psi, invmod(self.G, mod), mod)
        result = set()
        for root in range(2 * self.d):
            trial = mulmod(psi, monomial(self.d, root), mod)
            diff = sub(trial, self.one)
            if any(v % self.D for v in diff):
                continue
            scaled = multiply(
                scale(self.T**2 + 1, monomial(self.d, -self.d // 2)),
                tuple(v // self.D for v in diff),
            )
            word = self.unpack(tuple(centered(v, self.D) for v in scaled), phase=True)
            if word is not None and self.exponent_member(
                b, self.tagged(word), projective
            ):
                result.add(word)
        return result

    def decode_norm(self, b):
        mod = self.D**2
        norm = mulmod(b, automorphism(b, -1), mod)
        diff = sub(norm, scale(self.T**2 + 1, self.one))
        if any(v % self.D for v in diff):
            return None
        word = self.unpack(
            tuple(centered(v // self.D, self.D) for v in diff), phase=False
        )
        if word is None:
            return None
        x = self.tagged(word)
        return word if mulmod(x, automorphism(x, -1), mod) == norm else None


def input_only_lines(chart):
    # Only native basis data are used in this part of the replay.
    n, p, omega = chart.n, chart.p, chart.omega
    systematic = native_basis(n, p, omega)
    groups = {"systematic": systematic, "lll": reduce_rows(systematic, 0.99)}
    level = chart.k + 1
    modulus = 1 << (level + chart.k)
    results = {}
    for name, rows in groups.items():
        tested = 0
        hits = set()
        for row in rows:
            leading = sub(supplier(row, p, 16), monomial(n, 0))
            if not any(z % 2 for z in chart.cycle(tuple(v // 8 for v in leading))):
                continue
            h = supplier(row, p, modulus)
            for _ in range(level - 3):
                h = mulmod(h, h, modulus)
            diff = sub(h, monomial(n, 0))
            assert all(z % (1 << level) == 0 for z in diff)
            normalized = reduce_mod(
                scale(chart.q0, chart.cycle(tuple(z // (1 << level) for z in diff))),
                chart.mod,
            )
            hits.update(chart.decode_phase(normalized, projective=True))
            tested += 1
        results[name] = dict(
            written_rows=len(rows),
            independent_single_lines=tested,
            verified_words=sorted(hits),
        )
    return results


def small_carry_control(chart):
    """Compare every four-residue tuple with forward angular transitions."""
    trial = copy(chart)
    trial.k = 2
    trial.mod = 4
    x = add(trial.one, scale(2, monomial(trial.d, 1)))
    start = (0, x)
    queue = deque([start])
    states = {start}
    literal = set()
    while queue:
        old_u, unit = queue.popleft()
        literal.add(mulmod(power(trial.W, old_u), unit, trial.mod))
        for angle in (3, 4):
            carry, new_u = divmod(old_u + (angle & -angle), trial.d)
            new_unit = mulmod(unit, trial.factor[angle], trial.mod)
            if carry:
                new_unit = mulmod(new_unit, trial.V, trial.mod)
            state = (new_u, new_unit)
            if state not in states:
                states.add(state)
                queue.append(state)
    projective = literal | {reduce_mod(scale(-1, b), trial.mod) for b in literal}
    for b in product(range(trial.mod), repeat=trial.d):
        assert trial.exponent_member(b, x) == (b in literal)
        assert trial.exponent_member(b, x, projective=True) == (b in projective)
    return dict(
        residues_tested=trial.mod**trial.d,
        forward_states=len(states),
        literal_accepted=len(literal),
        projective_accepted=len(projective),
    )


def run():
    reports = []
    for n, p, omega in ((16, 65537, 2), (32, 641, 2)):
        f = add(monomial(n, 1), scale(-2, monomial(n, 0)))
        chart = AngularChart(n, p, omega, energy(f))
        planted = [f, multiply(monomial(n, n // 4 + 1), f)]
        angle_pairs = [
            (0, 0),
            (3, 4),
            (4 * chart.d + 1, chart.d + 2),
            (3, chart.k * chart.d // 4 + 1),
            (chart.k * chart.d + 3, 2),
        ]
        phase_checks = 0
        norm_checks = 0
        rejected = 0
        exact_carry_rejections = 0
        for f in planted:
            x = chart.tagged(f)
            # Any h/h* is unitary. Choose a unit which is not itself a root.
            h = add(monomial(chart.d, 1), scale(2, chart.one))
            rotation = mulmod(h, invmod(automorphism(h, -1), chart.D**2), chart.D**2)
            assert chart.decode_norm(mulmod(x, rotation, chart.D**2)) == f
            norm_checks += 1
            for e3, e4 in angle_pairs:
                b = chart.physical_phase(f, e3, e4)
                assert chart.decode_phase(b) == {f}
                assert chart.exponent_member(b, x)
                phase_checks += 1
                # A real scalar preserves the projective phase. The all-exponent
                # relation still has to reject scalar factors outside its group.
                for scalar in (3, 5, 7, 11):
                    bad = reduce_mod(scale(scalar, b), chart.mod)
                    if not chart.exponent_member(bad, x):
                        assert not chart.decode_phase(bad)
                        assert chart.decode_phase(bad, projective=True) == {f}
                        rejected += 1
                        break
                u = (e3 + 4 * e4) % chart.d
                # Once u is positive, dividing by W^u loses less than one
                # binary digit. Flip an omitted bit after division, then restore W^u.
                if u:
                    for site in range(chart.d):
                        shifted = add(
                            divide_w(b, u), scale(chart.D**2, monomial(chart.d, site))
                        )
                        perturbed = reduce_mod(
                            multiply(power(chart.W, u), shifted), chart.mod
                        )
                        if not chart.exponent_member(perturbed, x):
                            assert not chart.decode_phase(perturbed)
                            exact_carry_rejections += 1
                            break
        assert rejected and exact_carry_rejections
        independent = input_only_lines(chart)
        carry_control = small_carry_control(chart) if n == 16 else None
        reports.append(
            dict(
                degree=n,
                prime=p,
                omega=omega,
                cap=chart.bound,
                tag_radices=[chart.t, chart.T, chart.D],
                exponents=angle_pairs,
                planted_native_words=len(planted),
                direct_translated_phase_checks=phase_checks,
                unitary_norm_checks=norm_checks,
                wrong_multiplier_rejections=rejected,
                wrong_residual_carry_rejections=exact_carry_rejections,
                input_only_projective_supplier_lines=independent,
                exhaustive_mod_four_control=carry_control,
            )
        )
    return reports


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
