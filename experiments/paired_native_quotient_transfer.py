"""Exact native grade counts from an acquired Gaussian quotient generator."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt

from flint import fmpz, fmpz_poly
from folded_anchor_windows import (
    energy,
    evaluate,
    first_in_ball,
    native_basis,
    reduce_rows,
)
from native_pair_orbit_alias import (
    combine_readings,
    complete_small_shell,
    decode_mark,
    galois,
)


def multiply(h, z):
    a, b = h
    x, y = z
    return a * x - b * y, b * x + a * y


def signed_shift(state):
    return -state[1], state[0]


def gaussian_quotient(n, p, a, b):
    """Learn a native row in the actual two-coordinate quotient."""
    period = n // 2
    modulus = a**n + b**n
    lifted_root = a * pow(b, -1, modulus) % modulus
    rho = pow(lifted_root, period, p)
    best = reduce_rows(native_basis(2, p, rho), 0.99)
    for row in best:
        raw = row[0] + row[1] * pow(lifted_root, period, modulus)
        if energy(row) == p and gcd(modulus, raw) == p and gcd(a, p) == 1:
            return tuple(row), modulus
    raise ValueError("The supplied quotient does not have a certified Gaussian row")


class PairedTransfer:
    def __init__(self, n, p, a, bound, b=1):
        assert a > b and gcd(a, b) == 1 and (a**n + b**n) % p == 0
        self.n, self.p, self.a, self.b, self.bound = n, p, a, b, bound
        self.period = n // 2
        self.h, self.modulus = gaussian_quotient(n, p, a, b)
        self.reciprocal = pow(energy(self.h), -1, a)
        self.inverse_h = (self.h[0] * self.reciprocal, -self.h[1] * self.reciprocal)
        self.incoming_ranges = self.build_ranges()
        digit_bound = isqrt(bound)
        pool = product(range(-digit_bound, digit_bound + 1), repeat=2)
        self.pairs = tuple((v, energy(v)) for v in pool if energy(v) <= bound)
        self.ring = fmpz_poly([1] + [0] * (n - 1) + [1])
        self.transitions = cache(self.build_transitions)
        self.local_forms = cache(self.build_local_forms)
        self.count_states = 0
        self.mark_states = 0
        self.mark_edges = 0

    def build_ranges(self):
        # Exact coordinate ranges from the positive geometric inverse of a-X.
        span = isqrt(self.bound)
        payload = [multiply(self.h, t) for t in product((0, self.a - 1), repeat=2)]
        payload.extend(
            multiply(self.h, t) for t in product((-self.b, -1), (0, self.b - 1))
        )
        lo = [-span - max(v[j] for v in payload) for j in range(2)]
        hi = [span - min(v[j] for v in payload) for j in range(2)]
        ranges = []
        for i in range(self.n):
            low, high = 0, 0
            for k in range(self.n):
                wrap, pos = divmod(i - k, self.n)
                j = pos // self.period
                power = self.a ** (self.n - 1 - k) * self.b**k
                low += power * (-hi[j] if wrap % 2 else lo[j])
                high += power * (-lo[j] if wrap % 2 else hi[j])
            ranges.append(range(-((-low) // self.modulus), high // self.modulus + 1))
        return ranges

    def terminal_pairs(self):
        ranges = self.incoming_ranges[self.period - 1], self.incoming_ranges[-1]
        corners = product(*((r.start, r.stop - 1) for r in ranges))
        inverse_numerator = self.h[0], -self.h[1]
        projections = [multiply(inverse_numerator, v) for v in corners]
        quotient_ranges = []
        for j in range(2):
            lo = min(x[j] for x in projections)
            hi = max(x[j] for x in projections)
            quotient_ranges.append(range(-((-lo) // self.p), hi // self.p + 1))
        for value in product(*quotient_ranges):
            terminal = multiply(self.h, value)
            if all(x in r for x, r in zip(terminal, ranges)):
                yield terminal

    def build_transitions(self, packet, previous, lower_box):
        out = []
        for emitted, grade in self.pairs:
            rhs = tuple(x + self.b * y for x, y in zip(emitted, previous))
            t = tuple(x % self.a for x in multiply(self.inverse_h, rhs))
            if lower_box:
                if packet == 0:
                    t = t[0] - self.a, t[1]
                    if t[0] < -self.b or t[1] >= self.b:
                        continue
                elif any(x >= self.b for x in t):
                    continue
            numer = tuple(x - y for x, y in zip(rhs, multiply(self.h, t)))
            if any(x % self.a for x in numer):
                continue
            nxt = tuple(x // self.a for x in numer)
            if (
                nxt[0] in self.incoming_ranges[packet]
                and nxt[1] in self.incoming_ranges[self.period + packet]
            ):
                out.append((nxt, grade, emitted))
        return out

    def count(self):
        result = Counter()
        for special, terminal in product((False, True), self.terminal_pairs()):
            layer = {(signed_shift(terminal), 0): 1}
            for packet in range(self.period):
                self.count_states += len(layer)
                new = Counter()
                for (previous, used), mass in layer.items():
                    for nxt, grade, _ in self.transitions(packet, previous, special):
                        if used + grade > self.bound:
                            continue
                        if packet + 1 != self.period or nxt == terminal:
                            new[nxt, used + grade] += mass
                layer = new
            for (_, grade), mass in layer.items():
                result[grade] += mass
        return result

    def build_local_forms(self, packet, emitted):
        forms = []
        for phase in (1, -1, 3):
            coefficients = [0] * self.n
            for site, digit in zip((packet, packet + self.period), emitted):
                wrap, index = divmod(phase * site, self.n)
                coefficients[index] += -digit if wrap % 2 else digit
            forms.append(fmpz_poly(coefficients))
        u, v, w = forms
        return (*forms, u * v % self.ring, u * u % self.ring, w * v % self.ring)

    def marked_grade(self, grade, lanes=None):
        """Price a grade, optionally with one squared unit in each named lane."""
        assert lanes is None or (self.period % lanes == 0 and grade == lanes)
        empty = (0, *(fmpz_poly() for _ in range(6)))
        unit = (1, *empty[1:])
        target = grade if lanes is None else (1 << lanes) - 1
        result = empty

        for special, terminal in product((False, True), self.terminal_pairs()):

            @cache
            def reduce_from(packet, previous, used, terminal=terminal, special=special):
                self.mark_states += 1
                if packet == self.period:
                    return unit if previous == terminal and used == target else empty
                sums = empty
                for nxt, cost, emitted in self.transitions(packet, previous, special):
                    if lanes is None:
                        next_used = used + cost
                        if next_used > target:
                            continue
                    else:
                        flag = 1 << (packet % lanes)
                        if cost > 1 or (cost and used & flag):
                            continue
                        next_used = used | (flag if cost else 0)
                    factor = emitted[0] ** 2 if packet == 0 else 1
                    if not factor:
                        continue
                    mass, su, sv, sw, huv, huu, hwv = reduce_from(
                        packet + 1, nxt, next_used
                    )
                    if not mass:
                        continue
                    self.mark_edges += 1
                    u, v, w, uv, uu, wv = self.local_forms(packet, emitted)
                    lifted = (
                        mass,
                        su + mass * u,
                        sv + mass * v,
                        sw + mass * w,
                        (huv + u * sv + v * su + mass * uv) % self.ring,
                        (huu + 2 * u * su + mass * uu) % self.ring,
                        (hwv + w * sv + v * sw + mass * wv) % self.ring,
                    )
                    sums = tuple(x + factor * y for x, y in zip(sums, lifted))
                return sums

            part = reduce_from(0, signed_shift(terminal), 0)
            result = tuple(x + y for x, y in zip(result, part))
            reduce_from.cache_clear()
        mass, _, _, _, huv, huu, hwv = result
        assert mass and all(huv[i] % mass == 0 for i in range(self.n))
        densities = tuple(int(huv[i]) // mass for i in range(self.n))
        first = tuple(int(huu[i]) for i in range(self.n))
        second = tuple(int(hwv[i]) for i in range(self.n))
        return mass, combine_readings(densities, first, second)


def integer_root_control():
    n, p, omega = 16, 641, 160
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    a, stride = min((pow(omega, k, p), k) for k in range(1, 2 * n, 2))
    bound = min(energy(row) for row in reduce_rows(native_basis(n, p, omega), 0.99))
    transfer = PairedTransfer(n, p, a, bound)
    counts = transfer.count()
    assert counts == Counter({0: 1, 4: 96})
    print(
        f"Root {a} (Galois stride {stride}), second quotient row {transfer.h}, "
        f"cofactors {transfer.modulus // p}, {energy(transfer.h) ** (n // 2) // p}."
    )
    print(
        f"Native counts {dict(counts)}, {len(list(transfer.terminal_pairs()))} "
        f"canonical endpoints, {transfer.count_states} count states."
    )
    mass, mark = transfer.marked_grade(bound, lanes=4)
    words, stats = decode_mark(mark, bound, p, a)
    words = {galois(word, stride) for word in words}
    assert len(words) == 32 and all(not evaluate(word, omega, p) for word in words)
    print(
        f"Pivot mass {mass} from {transfer.mark_states} marked states, "
        f"{transfer.mark_edges} productive edge uses; field lift {stats}."
    )

    # Independent audit, strictly after the pair transfer and decoding.
    exact, tested = complete_small_shell(n, p, omega)
    assert counts[bound] == len(exact)
    assert words == {f for f in exact if all(energy(f[j::4]) == 1 for j in range(4))}
    print(
        f"Recovered all {len(words)} prescribed-profile minima. Audit checked {tested} words."
    )


def acquire_rational_root(n, p, omega, max_numerator):
    orbit_roots = {pow(omega, j, p): j for j in range(1, 2 * n, 2)}
    for a in range(2, max_numerator + 1):
        for b in range(1, a):
            if gcd(a, b) != 1 or gcd(b, p) != 1:
                continue
            root = a * pow(b, -1, p) % p
            if root in orbit_roots:
                return a, b, root, orbit_roots[root]
    raise ValueError("No rational root chart in the input budget")


def rational_root_control():
    n, p, omega = 8, 1777, 446
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    a, b, root, stride = acquire_rational_root(n, p, omega, 7)
    assert (a, b) == (7, 4)
    integral_root = min(pow(omega, j, p) for j in range(1, 2 * n, 2))
    assert integral_root == 189
    original_basis = reduce_rows(native_basis(n, p, omega), 0.99)
    bound = min(map(energy, original_basis))
    transfer = PairedTransfer(n, p, a, bound, b=b)
    counts = transfer.count()
    grade = min(g for g in counts if g)
    assert counts == Counter({0: 1, 9: 16}) and grade == 9
    mass, mark = transfer.marked_grade(grade)
    rotated, backend = decode_mark(mark, grade, p, root)
    words = {galois(word, stride) for word in rotated}
    assert mass == 18 and len(words) == counts[grade]
    assert all(energy(word) == grade and not evaluate(word, omega, p) for word in words)
    earlier, nodes = first_in_ball(original_basis, grade - 1)
    assert earlier is None
    print(
        f"Rational root {a}/{b}, least integral primitive root {integral_root}, "
        f"cofactor {transfer.modulus // p}, learned H={transfer.h}."
    )
    print(
        f"Counts {dict(counts)}, {len(list(transfer.terminal_pairs()))} endpoints, "
        f"{transfer.count_states} count states, pivot mass {mass}, decoder {backend}."
    )
    print(f"Recovered all {len(words)} minima; independent lower audit {nodes} nodes.")


def main():
    integer_root_control()
    rational_root_control()


if __name__ == "__main__":
    main()
