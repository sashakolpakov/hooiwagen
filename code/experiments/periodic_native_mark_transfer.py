"""Price native grades and fixed-pivot field moments on a four-track transfer."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import isqrt

from flint import fmpz, fmpz_poly
from folded_anchor_windows import (
    energy,
    evaluate,
    first_in_ball,
    native_basis,
    reduce_rows,
)
from native_pair_orbit_alias import combine_readings, decode_mark, orbit


def rotate(word):
    return (-word[-1], *word[:-1])


def difference_shift(word):
    shifted = rotate(word)
    other = rotate(rotate(shifted))
    return tuple(x - y for x, y in zip(shifted, other))


def quotient_energy_bound(a, cap, index):
    bound = cap * index**2
    upper = bound * (isqrt(a) + 2) ** 2 // (a - 1) ** 2
    lower = 0
    while lower < upper:
        x = (lower + upper + 1) // 2
        error = (a + 1) * x - bound
        if error <= 0 or error**2 <= 4 * a * x**2:
            lower = x
        else:
            upper = x - 1
    return lower


def floor_divide_ceiling(a, b):
    return -((-a) // b)


def progression(low, high, residue, step):
    first = residue + step * floor_divide_ceiling(low - residue, step)
    return range(first, high + 1, step)


class Chart:
    def __init__(self, n, prime, root, cap=None):
        assert n >= 8 and n & (n - 1) == 0 and pow(root, n, prime) == prime - 1
        self.n, self.prime, self.root = n, prime, root
        self.length = n // 4
        self.a = root * root % prime
        self.cap = self.a + 1 if cap is None else cap
        b = isqrt(self.a // 2)
        assert self.a == 2 * b**2 and b
        m = n // 2
        order = self.a**m + 1
        assert order % prime == 0
        self.index = order // prime
        phase = self.a ** (m // 4)
        if b * (phase - phase**3) % prime != root:
            b = -b
        assert b * (phase - phase**3) % prime == root
        self.b = b
        self.s_cap = quotient_energy_bound(self.a, self.cap, self.index)
        self.modulus = fmpz_poly([1] + [0] * (n - 1) + [1])
        self.inverse_numerator = self.inverse_product()
        self.terminal_states = 0
        self.path_states = 0
        self.transition_uses = 0
        self.pivot_values = set()
        self.transitions = cache(self.build_transitions)
        self.packet_forms = cache(self.build_packet_forms)

    def inverse_product(self):
        n, m, length = self.n, self.n // 2, self.length
        relative = [0] * n
        relative[1], relative[length], relative[3 * length] = -1, -self.b, self.b
        geometric = [0] * n
        for j in range(m):
            geometric[2 * j] = self.a ** (m - 1 - j)
        polynomial = fmpz_poly(relative) * fmpz_poly(geometric) % self.modulus
        return tuple(int(polynomial[i]) for i in range(n))

    def local_sites(self, packet):
        return tuple(packet + j * self.length for j in range(4))

    def residues(self, coset):
        return tuple(
            tuple(
                coset * self.inverse_numerator[i] % self.index
                for i in self.local_sites(r)
            )
            for r in range(self.length)
        )

    def terminal_packets(self, residues):
        bound = isqrt(self.s_cap)
        for word in product(
            *(progression(-bound, bound, r, self.index) for r in residues)
        ):
            if energy(word) <= self.s_cap:
                yield word

    def build_transitions(self, previous, residues):
        # Solve the four-dimensional local ball around W(previous)/(2b).
        sign = 1 if self.b > 0 else -1
        denom = 2 * abs(self.b)
        center = tuple(sign * v for v in difference_shift(previous))
        radius = isqrt(2 * self.index**2 * self.cap)
        intervals = [
            progression(
                floor_divide_ceiling(value - radius, denom),
                (value + radius) // denom,
                residue,
                self.index,
            )
            for value, residue in zip(center, residues)
        ]
        out = []
        for current in product(*intervals):
            s = energy(current)
            if s > self.s_cap:
                continue
            diff = difference_shift(current)
            numerators = [x - self.b * y for x, y in zip(previous, diff)]
            assert all(x % self.index == 0 for x in numerators)
            emitted = tuple(x // self.index for x in numerators)
            e = energy(emitted)
            if e <= self.cap:
                out.append((current, s, e, emitted))
        return out

    def build_packet_forms(self, packet, emitted):
        forms = []
        for phase in (1, -1, 3):
            values = [0] * self.n
            for site, digit in zip(self.local_sites(packet), emitted):
                wrap, pos = divmod(phase * site, self.n)
                values[pos] += -digit if wrap % 2 else digit
            forms.append(fmpz_poly(values))
        u, v, w = forms
        products = tuple(x * y % self.modulus for x, y in ((u, v), (u, u), (w, v)))
        return (*forms, *products)

    def advance_moments(self, aggregate, packet, emitted):
        count, su, sv, sw, huv, huu, hwv = aggregate
        factor = emitted[0] ** 2 if packet == 0 else 1
        if factor == 0:
            return None
        u, v, w, uv, uu, wv = self.packet_forms(packet, emitted)
        return (
            factor * count,
            factor * (su + count * u),
            factor * (sv + count * v),
            factor * (sw + count * w),
            factor * ((huv + u * sv + v * su + count * uv) % self.modulus),
            factor * ((huu + 2 * u * su + count * uu) % self.modulus),
            factor * ((hwv + w * sv + v * sw + count * wv) % self.modulus),
        )

    def price(self, moments=False, pivot_magnitude=None):
        result = Counter()
        empty = (0, *(fmpz_poly() for _ in range(6)))
        sums = defaultdict(lambda: empty)
        for coset in range(self.index):
            residue_by_packet = self.residues(coset)
            for final in self.terminal_packets(residue_by_packet[-1]):
                self.terminal_states += 1
                initial = (rotate(final), 0, 0)
                frontier = {initial: (1, *empty[1:])} if moments else {initial: 1}
                for packet, residues in enumerate(residue_by_packet):
                    nxt = defaultdict(lambda: empty) if moments else Counter()
                    self.path_states += len(frontier)
                    for (prev, s0, e0), value in frontier.items():
                        for current, s, e, emitted in self.transitions(prev, residues):
                            if s0 + s > self.s_cap or e0 + e > self.cap:
                                continue
                            if packet == self.length - 1 and current != final:
                                continue
                            if (
                                packet == 0
                                and pivot_magnitude is not None
                                and abs(emitted[0]) != pivot_magnitude
                            ):
                                continue
                            if packet == 0 and not moments:
                                self.pivot_values.add(abs(emitted[0]))
                            self.transition_uses += 1
                            key = current, s0 + s, e0 + e
                            if moments:
                                addition = self.advance_moments(value, packet, emitted)
                                if addition is not None:
                                    nxt[key] = tuple(
                                        x + y for x, y in zip(nxt[key], addition)
                                    )
                            else:
                                nxt[key] += value
                    frontier = nxt
                for (_, _, grade), value in frontier.items():
                    if moments:
                        sums[grade] = tuple(x + y for x, y in zip(sums[grade], value))
                    else:
                        result[grade] += value
        return sums if moments else result

    def to_word(self, poly):
        return tuple(int(poly[i]) for i in range(self.n))

    def read_mark(self, value):
        mass, _, _, _, h, first, second = value
        if not mass or not first or any(int(h[i]) % mass for i in range(self.n)):
            return None
        h = tuple(int(h[i]) // mass for i in range(self.n))
        try:
            mark = combine_readings(h, self.to_word(first), self.to_word(second))
        except AssertionError:
            return None
        return mark if any(mark) else None

    def moments_for_written_words(self, words):
        sums = (0, *(fmpz_poly() for _ in range(6)))
        for word in words:
            digits = tuple(
                tuple(word[j] for j in self.local_sites(i)) for i in range(self.length)
            )
            value = (1, *(fmpz_poly() for _ in range(6)))
            for i, packet in enumerate(digits):
                value = self.advance_moments(value, i, packet)
                if value is None:
                    break
            if value is not None:
                sums = tuple(x + y for x, y in zip(sums, value))
        return sums


def high_height_control():
    n, prime, root = 16, 11763130845074473217, 11760921391497905837
    assert fmpz(prime).is_prime()
    transfer = Chart(n, prime, root)
    counts = transfer.price()
    assert counts == Counter({243: 32, 0: 1})
    print(
        f"High-height native profile: cosets={transfer.index}, cap counts={dict(counts)}"
    )

    stats_before = transfer.path_states, transfer.transition_uses
    moments = transfer.price(moments=True)
    mark = transfer.read_mark(moments[243])
    assert mark is not None
    recovered, backend = decode_mark(mark, 243, prime, root)

    # Independent check after acquisition; at this cap the spectral bound
    # leaves only signed monomials as the integer g-quotients.
    assert transfer.index == 1 and transfer.s_cap == 1
    known = [0] * n
    known[1], known[transfer.length], known[3 * transfer.length] = (
        1,
        -transfer.b,
        transfer.b,
    )
    expected = orbit(tuple(known))
    assert recovered == expected and len(recovered) == 32
    assert {energy(word) for word in recovered} == {243}
    assert all(not evaluate(word, root, prime) for word in recovered)
    print(
        f"Pivot mass={moments[243][0]}, field decoder={backend}, restored={len(recovered)}"
    )
    print(
        f"DP states/transitions for counts={stats_before}, with marked pass totals="
        f"{transfer.path_states, transfer.transition_uses}."
    )


def two_orbit_control():
    n, prime, root = 16, 113607841, 11572141
    assert fmpz(prime).is_prime()
    transfer = Chart(n, prime, root)
    counts = transfer.price()
    grade = min(e for e in counts if e)
    assert counts == Counter({grade: 64, 0: 1}) and grade == 19 and transfer.index == 97
    full_moments = transfer.price(moments=True)[grade]
    first_orbit = set()
    attempted = []
    for magnitude in sorted(transfer.pivot_values - {0}):
        cut_moments = transfer.price(moments=True, pivot_magnitude=magnitude)[grade]
        mark = transfer.read_mark(cut_moments)
        attempted.append((magnitude, cut_moments[0], mark is not None))
        if mark is not None:
            first_orbit, _ = decode_mark(mark, grade, prime, root)
            if first_orbit:
                break
    assert len(first_orbit) == 32 and all(energy(word) == grade for word in first_orbit)
    assert counts[grade] - len(first_orbit) == 2 * n
    known_moments = transfer.moments_for_written_words(first_orbit)
    residual = tuple(x - y for x, y in zip(full_moments, known_moments))
    mark = transfer.read_mark(residual)
    assert mark is not None
    second_orbit, _ = decode_mark(mark, grade, prime, root)
    assert len(second_orbit) == 32 and first_orbit.isdisjoint(second_orbit)
    recovered = first_orbit | second_orbit
    assert all(
        energy(word) == grade and not evaluate(word, root, prime) for word in recovered
    )

    # Independent lower-cap check after acquisition, with the original native basis.
    prior, nodes = first_in_ball(
        reduce_rows(native_basis(n, prime, root), 0.99), grade - 1
    )
    assert prior is None
    print(f"Index 97 counts {dict(counts)}; attempted pivot bins {attempted}.")
    print(
        f"Priced and restored both signed orbits without an initial word. Original lower-cap audit {nodes} nodes."
    )


def main():
    high_height_control()
    two_orbit_control()


if __name__ == "__main__":
    main()
