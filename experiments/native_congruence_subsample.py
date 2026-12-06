"""Certify exact native counts by a few rounded congruences on a physical chart.

Auxiliary states use only the rank of the selected rows over a small prime q.
Each stores the entire multiplicity and at most two attainable ORIGINAL
residues (with witnesses). This suffices to certify that an accepted
auxiliary state is wholly native or to produce a genuine counterexample.
"""

from collections import Counter
from dataclasses import dataclass
from math import isqrt


def center(x, prime):
    return (x + prime // 2) % prime - prime // 2


def basis(rows, q):
    """The reduced row basis with a positive leading one in each row."""
    reduced = {}
    for raw in rows:
        row = list(raw)
        for i, v in sorted(reduced.items()):
            if row[i]:
                c = row[i]
                row = [(a - c * b) % q for a, b in zip(row, v)]
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is None:
            continue
        inv = pow(row[pivot], -1, q)
        row = tuple(x * inv % q for x in row)
        for i, v in list(reduced.items()):
            if v[pivot]:
                reduced[i] = tuple((a - v[pivot] * b) % q for a, b in zip(v, row))
        reduced[pivot] = row
    return tuple(v for _, v in sorted(reduced.items()))


def coordinates(row, base, q):
    coeff = tuple(row[next(i for i, x in enumerate(v) if x)] for v in base)
    if any((a - sum(c * v[j] for c, v in zip(coeff, base))) % q for j, a in enumerate(row)):
        return None
    return coeff


@dataclass
class Summary:
    count: int
    records: list  # Each pair consists of an original residue and a packed witness.

    def extend(self, other, increment, digit, radix, p):
        self.count += other.count
        if len(self.records) < 2:
            for residue, word in other.records:
                value = (residue + increment) % p
                if all(a != value for a, _ in self.records):
                    self.records.append((value, radix * word + digit))
                    if len(self.records) == 2:
                        break


class NativeGrade:
    def __init__(self, n, p, omega, energy, q, signed):
        if pow(omega, n, p) != p - 1 or n < 2 or n & (n - 1):
            raise ValueError("Expected a primitive dyadic native root")
        if q < 3 or any(q % j == 0 for j in range(2, isqrt(q) + 1)):
            raise ValueError("Use a small odd prime for the auxiliary readings")
        if energy < 1:
            raise ValueError("Search a positive original grade")
        self.n, self.p, self.q, self.energy = n, p, q, energy
        self.weights = tuple(pow(omega, i, p) for i in range(n))
        self.radius = isqrt(energy)
        self.radix = 2 * self.radius + 1
        self.digits = range(-self.radius if signed else 0, self.radius + 1)
        self.work = Counter()
        self.rows = {}

    def row(self, multiplier):
        if multiplier not in self.rows:
            self.rows[multiplier] = tuple(
                ((self.q * center(multiplier * w, self.p) + self.p // 2) // self.p) % self.q
                for w in self.weights
            )
        return self.rows[multiplier]

    def unpack(self, word):
        digits = []
        for _ in range(self.n):
            word, d = divmod(word, self.radix)
            digits.append(d - self.radius)
        assert word == 0
        return tuple(reversed(digits))

    def price(self, base, filters):
        q = self.q
        states = {(0, (0,) * len(base)): Summary(1, [(0, 0)])}
        self.work["DP calls"] += 1
        for site, weight in enumerate(self.weights):
            new = {}
            for (cost, key), bucket in states.items():
                for digit in self.digits:
                    grade = cost + digit * digit
                    if grade > self.energy or (site == self.n - 1 and grade != self.energy):
                        continue
                    nxt = tuple((a + v[site] * digit) % q for a, v in zip(key, base))
                    index = grade, nxt
                    dst = new.get(index)
                    if dst is None:
                        dst = new[index] = Summary(0, [])
                    dst.extend(bucket, weight * digit, digit + self.radius, self.radix, self.p)
                    self.work["transitions"] += 1
            states = new
            self.work["max layer"] = max(self.work["max layer"], len(states))

        surviving = 0
        foreign = native = None
        for (_, key), bucket in states.items():
            if any(2 * abs(center(sum(a * b for a, b in zip(row, key)), q)) > self.energy
                   for row in filters):
                continue
            surviving += bucket.count
            for residue, code in bucket.records:
                if residue and foreign is None:
                    foreign = (residue, self.unpack(code))
                if not residue and native is None:
                    native = self.unpack(code)
        return surviving, foreign, native

    def check_native(self, x):
        return (x is not None and sum(a * a for a in x) == self.energy
                and sum(a * b for a, b in zip(x, self.weights)) % self.p == 0)

    def adaptive(self, cap):
        """Add an original-prime multiplier computed from each foreign witness."""
        multipliers, trace = [], []
        for _ in range(cap + 1):
            rows = [self.row(t) for t in multipliers]
            base = basis(rows, self.q)
            filters = [coordinates(row, base, self.q) for row in rows]
            count, foreign, native = self.price(base, filters)
            trace.append((len(multipliers), len(base), count))
            if foreign is None:
                if count and not self.check_native(native):
                    raise ArithmeticError("Exact positive count without an original witness")
                return (count, native), multipliers, trace
            if len(multipliers) == cap:
                return None, multipliers, trace
            residue, word = foreign
            t = self.p // 2 * pow(residue, -1, self.p) % self.p
            reading = sum(x * a for x, a in zip(word, self.row(t)))
            if 2 * abs(center(reading, self.q)) <= self.energy:
                raise ValueError("The auxiliary modulus is too small to exclude this antipode")
            assert t not in multipliers
            multipliers.append(t)
        raise AssertionError("The loop always terminates at its cap")

    def menu_search(self, multipliers, cap):
        """Find a separating subpanel of rank at most cap, or exhaust this supplier."""
        rows = list(dict.fromkeys(self.row(t) for t in multipliers))
        failed = set()

        def visit(base):
            if base in failed:
                return None
            coeff = [coordinates(row, base, self.q) for row in rows]
            count, foreign, native = self.price(base, [v for v in coeff if v is not None])
            if foreign is None:
                assert not count or self.check_native(native)
                return count, native, len(base)
            if len(base) < cap:
                _, word = foreign
                for row, v in zip(rows, coeff):
                    if v is None and 2 * abs(center(sum(a * x for a, x in zip(row, word)), self.q)) > self.energy:
                        result = visit(basis((*base, row), self.q))
                        if result is not None:
                            return result
            failed.add(base)
            return None

        return visit(())


def brute(trial):
    hits = []

    def visit(prefix, left):
        if len(prefix) == trial.n:
            if left == 0 and trial.check_native(prefix):
                hits.append(prefix)
            return
        for x in trial.digits:
            if x * x <= left:
                visit(prefix + (x,), left - x * x)

    visit((), trial.energy)
    return hits


def first_shell():
    # Previously studied native input; q was selected after testing several
    # small primes. The adaptive run knows neither the minimum nor its words.
    n, p, omega, q = 8, 881, 767, 31
    work = Counter()
    for energy in range(1, 11):
        trial = NativeGrade(n, p, omega, energy, q, signed=True)
        result, panel, trace = trial.adaptive(cap=12)
        assert result is not None
        count, word = result
        direct = brute(trial)  # independent audit, outside the price
        assert len(direct) == count and (not count or word in direct)
        work["DP calls"] += trial.work["DP calls"]
        work["transitions"] += trial.work["transitions"]
        work["max layer"] = max(work["max layer"], trial.work["max layer"])
        if count:
            break
    assert energy == 7 and count == 16
    print("All signed grades below seven empty; at seven count, original word", count, word)
    print("Input-derived multipliers, surviving counts", panel, [n for _, _, n in trace])
    print("Whole minimum search", dict(work))

    # The five arithmetic counterexamples supply a reusable finite family.
    # Test smaller-rank subpanels, also allowing the fixed multipliers 1..5.
    menu = (*panel, *range(1, 6))
    menu_trial = NativeGrade(n, p, omega, energy, q, signed=True)
    assert menu_trial.menu_search(menu, 3) is None
    answer = menu_trial.menu_search(menu, 4)
    assert answer is not None and answer[0] == count and answer[1] in direct and answer[2] == 4
    print("Exact minimum separating rank in the ten-row supplier", answer[2], dict(menu_trial.work))


def dependent_guards():
    # Record the first repeat in a predetermined prefix of multipliers. This
    # case was selected to expose the benefit of including all dependent rows.
    trial = NativeGrade(8, 65537, 64, 17, 67, signed=False)
    classes = {}
    for t in range(1, 2 * trial.n * trial.q + 1):
        base = basis((trial.row(t),), trial.q)
        if not base:
            continue
        previous = classes.get(base)
        if previous is not None:
            break
        classes[base] = t
    else:
        raise AssertionError("Expected at least one repeated line")
    guards = [coordinates(trial.row(a), base, trial.q) for a in (previous, t)]
    single = [trial.price(base, [g])[0] for g in guards]
    combined = trial.price(base, guards)[0]
    assert (previous, t) == (187, 374) and single == [361, 372] and combined == 199
    actual = brute(trial)
    assert len(actual) == 5
    for x in actual:
        for a in (previous, t):
            assert 2 * abs(center(sum(z * v for z, v in zip(x, trial.row(a))), trial.q)) <= trial.energy
    print("One auxiliary coordinate mod 67: supplier, separate survivor counts, combined count",
          (previous, t), single, combined)


if __name__ == "__main__":
    first_shell()
    dependent_guards()
