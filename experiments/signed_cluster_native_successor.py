"""An exact signed-cluster certificate on a fresh degree-64 native input."""

import argparse
from collections import Counter
from itertools import combinations, product
from math import isqrt


def prime(v):
    return v > 1 and all(v % j for j in range(2, isqrt(v) + 1))


def native_input():
    n = 64
    p = 2**37 + 1
    while not prime(p):
        p += 2 * n
    for base in range(2, p):
        omega = pow(base, (p - 1) // (2 * n), p)
        if pow(omega, n, p) == p - 1:
            return n, p, omega
    raise AssertionError("no primitive root of the required order")


def rotate_gap_templates(circle, e, k, limit, signed_choices, n):
    """A leading positive atom occupies zero; the other sites lie in 1..limit."""
    assert limit <= (k - 1) * circle // e and (signed_choices or circle == 2 * n)
    for span in range(k - 1, limit + 1):
        if k == 1:
            yield (0,)
            continue
        for earlier in combinations(range(1, span), k - 2):
            sites = earlier + (span,)
            for corrections in product(
                (0, n) if signed_choices else (0,), repeat=k - 1
            ):
                controls = (0,) + tuple(i + c for i, c in zip(sites, corrections))
                if len({z % n for z in controls}) == k:
                    yield controls


class AffinePrice:
    def __init__(self, n, p, omega):
        self.n, self.p = n, p
        self.powers = [pow(omega, j, p) for j in range(2 * n)]
        self.words, self.table = [], []
        for size in range(4):
            records, index = [], {}
            for sites in combinations(range(n), size):
                mask = sum(1 << j for j in sites)
                for signs in product((0, n), repeat=size):
                    word = tuple(j + s for j, s in zip(sites, signs))
                    label = sum(self.powers[j] for j in word) % p
                    records.append((label, mask, word))
                    index.setdefault(label, []).append((mask, word))
            self.words.append(records)
            self.table.append(index)
        self.calls, self.probes = Counter(), Counter()
        self.left_by_sizes = {}

    def left_records(self, left_size, right_size):
        # A unique split in physical-site order leaves room for the right sites.
        sizes = (left_size, right_size)
        if sizes not in self.left_by_sizes:
            self.left_by_sizes[sizes] = [
                (label, mask, word)
                for label, mask, word in self.words[left_size]
                if not mask & 1 and word[-1] % self.n < self.n - right_size
            ]
        return self.left_by_sizes[sizes]

    def complete(self, pins, remaining, grade):
        self.calls[grade] += 1
        target = -sum(self.powers[j] for j in pins) % self.p
        forbidden = sum(1 << j for j in {v % self.n for v in pins})
        assert 0 <= remaining <= 6 and forbidden & 1
        if remaining <= 3:
            self.probes[grade] += 1
            for mask, word in self.table[remaining].get(target, ()):
                if not mask & forbidden:
                    return self.verify(pins + word, grade)
            return None

        left_size = remaining - 3
        index = self.table[3]
        probes = 0
        for label, mask, left in self.left_records(left_size, 3):
            if mask & forbidden:
                continue
            probes += 1
            for other_mask, right in index.get((target - label) % self.p, ()):
                if not other_mask & forbidden and left[-1] % self.n < right[0] % self.n:
                    self.probes[grade] += probes
                    return self.verify(pins + left + right, grade)
        self.probes[grade] += probes
        return None

    def verify(self, slots, grade):
        digits = [0] * self.n
        for j in slots:
            digits[j % self.n] += 1 if j < self.n else -1
        assert sum(x * x for x in digits) == grade
        assert sum(x * h for x, h in zip(digits, self.powers)) % self.p == 0
        return tuple(digits)


def successor_bound(n, e, k, step):
    period = 2 * n
    slack = (k - 1) * period - e * step
    assert 0 < step < period and slack >= 0
    from math import gcd

    can_meet_antipode = True
    if gcd(k - 1, e) == 1:
        can_meet_antipode = any(
            (step + n - j * step) % period <= slack for j in range(e)
        )
    return slack, (4 if can_meet_antipode else 2) * slack, can_meet_antipode


def exclude_through_nine(pricer, audit):
    n = pricer.n
    for e in range(1, 10):
        k = max(1, e - 6)
        # The independent audit uses the ordinary n-site circle, all signs,
        # and the unconditional averaging bound at every grade.
        if not audit and e in (8, 9):
            step = (k - 1) * 2 * n // e
            slack, new_cost, antipodes = successor_bound(n, e, k, step)
            assert new_cost < e
            print(
                f"  grade {e} strict successor: step={step}, slack={slack}, "
                f"opposite overlap possible={antipodes}, energy upper={new_cost}"
            )
            attempts = rotate_gap_templates(2 * n, e, k, step - 1, False, n)
        else:
            attempts = rotate_gap_templates(n, e, k, (k - 1) * n // e, True, n)
        for marks in attempts:
            assert pricer.complete(marks, e - k, e) is None

        # Exactly one absolute digit of size two, exactly two, or one of size
        # three exhausts the nonunit possibilities through nine.
        if e >= 4:
            assert pricer.complete((0, 0), e - 4, e) is None
        if e >= 8:
            for j in range(1, n):
                for sign in (0, n):
                    mark = j + sign
                    assert pricer.complete((0, 0, mark, mark), e - 8, e) is None
        if e == 9:
            assert pricer.complete((0, 0, 0), 0, e) is None
        print(
            f"  grade {e}: empty, {pricer.calls[e]} joint calls, {pricer.probes[e]} dictionary probes"
        )


def audit_near_regular(n):
    # This ordinary signed circle survives the strict span-28 tests. It
    # independently checks boundary, wrap and opposite-sign conventions.
    sites = {j * (2 * n) // 9 for j in range(9)}
    assert not any((x + n) % (2 * n) in sites for x in sites)
    cyclic = sorted(sites)
    extended = cyclic + [2 * n + x for x in cyclic]
    assert min(extended[i + 2] - extended[i] for i in range(9)) == 28
    shifted = {(z + 28) % (2 * n) for z in sites}
    b = len(sites - shifted)
    a = len(sites & {(z + n) % (2 * n) for z in shifted})
    digits = [int(j in sites) - int(j + n in sites) for j in range(n)]
    rotated = [int(j in shifted) - int(j + n in shifted) for j in range(n)]
    actual = sum((x - y) ** 2 for x, y in zip(digits, rotated))
    assert (b, a, actual) == (4, 0, 8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--audit",
        action="store_true",
        help="also prove the lower bound by ordinary unsigned-circle coverage",
    )
    args = parser.parse_args()
    n, p, omega = native_input()
    assert (n, p, omega) == (64, 137438954113, 58116931356)
    print(f"n={n}, p={p}, omega={omega}")
    pricer = AffinePrice(n, p, omega)
    print(
        "lower word counts",
        [len(x) for x in pricer.words],
        "distinct labels",
        [len(x) for x in pricer.table],
    )
    exclude_through_nine(pricer, False)
    assert sum(pricer.calls.values()) == 632
    audit_near_regular(n)
    for marks in rotate_gap_templates(n, 10, 4, 19, True, n):
        word = pricer.complete(marks, 6, 10)
        if word is not None:
            print(
                "  grade 10 first hit",
                pricer.calls[10],
                "marks",
                marks,
                "dictionary probes",
                pricer.probes[10],
            )
            print("  physical signed sites", [(i, z) for i, z in enumerate(word) if z])
            break
    else:
        raise AssertionError("no grade-ten hit")
    assert pricer.calls[10] == 58 and pricer.probes.total() == 104318589
    print(
        "main joint calls",
        pricer.calls.total(),
        "dictionary probes",
        pricer.probes.total(),
    )
    if args.audit:
        pricer.calls.clear()
        pricer.probes.clear()
        exclude_through_nine(pricer, True)
        assert pricer.calls.total() == 646 and pricer.probes.total() == 94302245
        print(
            "independent lower cover:",
            pricer.calls.total(),
            "joint calls,",
            pricer.probes.total(),
            "dictionary probes",
        )


if __name__ == "__main__":
    main()
