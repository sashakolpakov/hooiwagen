"""Recover a native first-shell reading from nine separately acquired lists.

Run python3 experiments/native_coded_absolute_reading.py. The marked digit
transfer stores a rounded prime counter and one Gaussian symbol. Four-digit
readings first occur in the decoder. All first menus at one grade are fixed
before physical completion; an independent exact-shell audit runs last.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt

from absolute_affine_tower import (
    OMEGA,
    N,
    P,
    certified_place,
    interleave,
    native_sum,
    norm,
    rounded,
    shell,
)

WINDOW = 2 * N**2 - 1
POSITIONS = tuple(product(range(3), repeat=2))
CORRECTIONS = tuple(product(range(3), repeat=4))


def symbol(reading, at, modulus):
    a, b, c, d = reading
    x, y = at
    return ((a + c * x - d * y) % modulus, (b + c * y + d * x) % modulus)


class CodedSource:
    def __init__(self):
        self.work = Counter()
        self.tables = {}

    def table(self, energy, scale, place, at, pin):
        key = (energy, scale, place, at, pin)
        if key in self.tables:
            return self.tables[key]
        # Right tables never carry a symbol or depend on a place/pin.
        marked = at is not None
        modulus = place.mod if marked else 1
        weights = (
            [symbol(row, at, modulus) for row in place.basis]
            if marked
            else [(0, 0)] * (N // 2)
        )
        states = {(0, 0, 0, 0)}
        for j, (wr, wi) in enumerate(weights):
            power = pow(OMEGA, 2 * j + int(not marked), P)
            coeff = rounded(power, (WINDOW, scale))
            new = set()
            for old, counter, real, imag in states:
                top = isqrt(energy - old)
                if marked and j == 0:
                    digits = (pin,) if pin <= top else ()
                else:
                    digits = range(-top, top + 1)
                for digit in digits:
                    new.add(
                        (
                            old + digit**2,
                            (counter + coeff * digit) % WINDOW,
                            (real + wr * digit) % modulus,
                            (imag + wi * digit) % modulus,
                        )
                    )
                    self.work["DP digit transitions"] += 1
            states = new
            self.work["maximum DP layer"] = max(
                self.work["maximum DP layer"], len(states)
            )
        self.work["marked tables" if marked else "plain tables"] += 1
        final = [(r, (a, b)) for e, r, a, b in states if e == energy]
        self.work["final DP records"] += len(final)
        self.tables[key] = final
        return final

    def menu(self, energy, left, pin, place):
        choices = []
        for at in POSITIONS:
            best = None
            for scale in range(1, N + 1):
                right = {
                    r for r, _ in self.table(energy - left, scale, None, None, None)
                }
                support = set()
                for r, v in self.table(left, scale, place, at, pin):
                    for err in range(-(energy // 2), energy // 2 + 1):
                        self.work["rounded counter probes"] += 1
                        if (err - r) % WINDOW in right:
                            support.add(v)
                            break
                self.work["scales priced"] += 1
                if best is None or len(support) < len(best[1]):
                    best = scale, support
            choices.append(best)
        return choices


def lift(choices, place, work):
    sizes = [len(values) for _, values in choices]
    if 0 in sizes:
        return (), [], None, 0
    score = sum((Fraction(1, s) for s in sizes), Fraction())
    bound = int(8 / (score - 1)) if score > 1 else None
    prefixes = [(0,) * 4]
    widths = []
    period = 1
    for _ in range(place.t):
        modulus = 3 * period
        allowed = [
            {(a % modulus, b % modulus) for a, b in values} for _, values in choices
        ]
        next_prefixes = []
        for lo in prefixes:
            for delta in CORRECTIONS:
                work["coefficient lifts tested"] += 1
                reading = tuple(a + period * b for a, b in zip(lo, delta, strict=True))
                for at, possible in zip(POSITIONS, allowed, strict=True):
                    work["list probes in coefficient lifting"] += 1
                    if symbol(reading, at, modulus) not in possible:
                        break
                else:
                    next_prefixes.append(reading)
        prefixes = next_prefixes
        widths.append(len(prefixes))
        assert bound is None or len(prefixes) <= bound
        period = modulus
    assert len(set(prefixes)) == len(prefixes)
    return tuple(prefixes), widths, score, bound


def rotate(words):
    orbit = set()
    for word in words:
        for _ in range(2 * N):
            orbit.add(word)
            word = (-word[-1],) + word[:-1]
    return orbit


def audit(history):
    work = Counter()
    for energy, (place, arms, results) in history.items():
        actual_shell = set()
        pinned = {k: set() for k in arms}
        bins = {k: [set() for _ in POSITIONS] for k in arms}
        for word in shell(N, energy):
            work["full physical words audited"] += 1
            a = word[::2]
            native = native_sum(word, 0, 1) == 0
            if native:
                actual_shell.add(word)
            key = (norm(a), a[0])
            if key not in arms:
                continue
            if native:
                pinned[key].add(word)
            choices = arms[key]["choices"]
            reading = place.label(a)
            for i, (scale, _) in enumerate(choices):
                coeffs = audit_rounded_weights(scale)
                r = sum(d * h for d, h in zip(word, coeffs, strict=True)) % WINDOW
                if 2 * min(r, WINDOW - r) <= energy:
                    bins[key][i].add(symbol(reading, POSITIONS[i], place.mod))
                work["chosen-scale physical record checks"] += 1
        assert actual_shell == results
        for key, arm in arms.items():
            assert pinned[key] == arm["words"]
            assert bins[key] == [v for _, v in arm["choices"]]
            expected = {place.label(w[::2]) for w in pinned[key]}
            assert expected == arm["winning"]
            if arm["keys"]:
                assert Fraction(len(expected), len(arm["keys"])) == arm["mass"]
        print(f"verified original shell at e={energy}: {len(actual_shell)} words")
    return work


@cache
def audit_rounded_weights(scale):
    return tuple(rounded(pow(OMEGA, i, P), (WINDOW, scale)) for i in range(N))


def main():
    assert pow(OMEGA, N, P) == P - 1
    source = CodedSource()
    work = Counter()
    history = {}
    for energy in range(1, N + 1):
        place = certified_place(N // 2, energy)
        arms = {}
        for left in range(energy + 1):
            for pin in range(1, isqrt(energy) + 1):
                if left < pin**2:
                    continue
                choices = source.menu(energy, left, pin, place)
                keys, widths, score, bound = lift(choices, place, work)
                arms[left, pin] = {
                    "choices": choices,
                    "keys": keys,
                    "widths": widths,
                    "score": score,
                    "bound": bound,
                }
        all_hits = set()
        for (left, pin), arm in arms.items():
            winning, words = set(), set()
            for reading in arm["keys"]:
                a = place.decode(reading)
                work["first-place decodes"] += 1
                if norm(a) != left or a[0] != pin:
                    continue
                work["original right fibers"] += 1
                rhs = (-native_sum(a, 0, 2)) % P
                for b in shell(N // 2, energy - left):
                    work["actual right words tested"] += 1
                    if native_sum(b, 1, 2) == rhs:
                        work["native matched pairs"] += 1
                        word = interleave(a, b)
                        assert norm(word) == energy and native_sum(word, 0, 1) == 0
                        words.add(word)
                        winning.add(reading)
            mass = (
                Fraction(len(winning), len(arm["keys"])) if arm["keys"] else Fraction()
            )
            arm.update(words=words, winning=winning, mass=mass)
            all_hits |= rotate(words)
            if arm["score"] is not None:
                sizes = [len(vals) for _, vals in arm["choices"]]
                scales = [scale for scale, _ in arm["choices"]]
                print(
                    f"  split=({left},{energy - left}) pin={pin} sizes={sizes} scales={scales}"
                    f" I={arm['score']} bound={arm['bound']} widths={arm['widths']}"
                    f" winning keys={len(winning)} pinned words={len(words)} mass={mass}"
                )
        occupied = [arm for arm in arms.values() if arm["keys"]]
        total = sum((arm["mass"] for arm in occupied), Fraction())
        pooled_wins = sum(len(arm["winning"]) for arm in occupied)
        pooled_keys = sum(len(arm["keys"]) for arm in occupied)
        uniform_labels = Fraction(pooled_wins, pooled_keys) if occupied else Fraction()
        total_arms = (energy + 1) * isqrt(energy)
        print(
            f"e={energy} t={place.t} feasible split/pin arms={len(arms)}/{total_arms}"
            f" occupied={len(occupied)} rotated native words={len(all_hits)}"
            f" uniform-all-arm mass={total / total_arms} feasible-arm mass={total / len(arms)}"
            f" uniform-occupied-arm mass={total / len(occupied) if occupied else 0}"
            f" pooled-label mass={uniform_labels}"
        )
        history[energy] = place, arms, all_hits
        if all_hits:
            representative = min(all_hits)
            orbit = rotate({representative})
            print(
                f"signed orbit of {representative} comprises "
                f"{len(orbit)}/{len(all_hits)} recovered shell words"
            )
            assert orbit <= all_hits
            break
    print("first occupied grade", max(history))
    print("projected source", dict(sorted(source.work.items())))
    print("lifting and exact completion", dict(sorted(work.items())))
    print("independent verification", dict(sorted(audit(history).items())))


if __name__ == "__main__":
    main()
