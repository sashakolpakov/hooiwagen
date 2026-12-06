"""Certified native SVP search with explicit or input-derived AP filters.

Run python3 experiments/fourier_shell_selection.py for the explicit replay. Add
--mode input-only to derive the filters and energy schedule from the native
instance. Both modes require python-flint and check the results afterwards.
For a supplied instance, run
python3 experiments/fourier_shell_selection.py --instance 64 67073 1266 --first-witness
to check the native equations and Gaussian fiber without a reference enumeration.
"""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from math import isqrt

from flint import acb, arb, arb_mat, ctx, fmpz

if __package__:
    from .gaussian_terminal import gaussian_target, price
else:
    from gaussian_terminal import gaussian_target, price


@dataclass(frozen=True)
class Instance:
    degree: int
    prime: int
    root: int
    step: int
    energy_cap: int
    length: int


CASES = {
    "n8": Instance(8, 337, 191, 248, 6, 32),
    "n16": Instance(16, 257, 136, 3, 3, 32),
}


class MorePrecisionNeeded(Exception):
    pass


def validate_native(n, p, omega):
    if n < 1 or n & (n - 1) or p < 3 or not fmpz(p).is_prime():
        raise ValueError("expected a positive dyadic degree and an odd prime")
    if pow(omega, n, p) != p - 1:
        raise ValueError("expected a root of order 2n")


def carrier_menu(n, p, omega):
    """One representative per signed-rotation class of the dyadic carriers."""
    validate_native(n, p, omega)
    steps = {1}
    for j in range(n.bit_length()):
        power = pow(omega, 1 << j, p)
        for carrier in ((1 + power) % p, (1 - power) % p):
            if carrier:
                steps.update((carrier, pow(carrier, -1, p)))
    roots = [pow(omega, i, p) for i in range(2 * n)]
    return sorted({min(g * u % p for u in roots) for g in steps})


class FourierSuffixes:
    """Real Fourier sums for all suffixes, remaining energies and AP frequencies."""

    def __init__(self, case):
        n, p = case.degree, case.prime
        validate_native(n, p, case.root)
        if case.step % p == 0 or case.energy_cap < 1 or not 1 <= case.length <= p:
            raise ValueError("invalid AP step, energy cap or AP length")
        self.case = case
        self.axes = [pow(case.root, i, p) for i in range(n)]

        @lru_cache(maxsize=None)
        def cosine(residue):
            return (arb(2 * residue) / p).cos_pi()

        self.cosine = cosine
        self.values = [[] for _ in range(n + 1)]
        self.transitions = 0
        self.extend(case.energy_cap)

    def extend(self, cap):
        """Append only the new energies, keeping all lower-energy tables."""
        case = self.case
        first = len(self.values[-1])
        for energy in range(first, cap + 1):
            self.values[-1].append([arb(int(energy == 0)) for _ in range(case.length)])
        for i in reversed(range(case.degree)):
            following = self.values[i + 1]
            for energy in range(first, cap + 1):
                current = following[energy][:]
                for digit in range(1, isqrt(energy) + 1):
                    phase = case.step * digit * self.axes[i] % case.prime
                    previous = following[energy - digit * digit]
                    for frequency in range(case.length):
                        current[frequency] += (
                            2 * self.cosine(frequency * phase % case.prime) * previous[frequency]
                        )
                    self.transitions += case.length
                self.values[i].append(current)


def fit_filter(frequencies, rounding_bits=20):
    """Fit a real filter by a ridge solve and enforce exact integer normalization."""
    length = len(frequencies)
    ridge = arb(1) / 64
    gram = arb_mat([
        [frequencies[abs(j - k)] + (ridge if j == k else 0)
         for k in range(length)]
        for j in range(length)
    ])
    try:
        solution = gram.solve(arb_mat([[arb(1)] for _ in range(length)]))
    except (ValueError, ZeroDivisionError) as exc:
        raise MorePrecisionNeeded from exc
    scale = sum((solution[j, 0] for j in range(length)), arb(0))
    if not scale.is_finite() or not scale > 0:
        raise MorePrecisionNeeded
    denominator = 1 << rounding_bits
    numerators = []
    for j in range(length):
        coefficient = denominator * solution[j, 0] / scale
        if not coefficient.is_finite():
            raise MorePrecisionNeeded
        midpoint = coefficient.mid().fmpq()
        numerators.append(int((2 * midpoint.p + midpoint.q) // (2 * midpoint.q)))
    numerators[0] += denominator - sum(numerators)
    return numerators, denominator


@dataclass
class SelectionWork:
    suffix_updates: int = 0
    zero_digit_copies: int = 0
    fits: int = 0
    root_scores: int = 0
    child_masses: int = 0


class ShellSearch:
    """A native completion contributes exactly one to its prefix mass."""

    def __init__(self, suffixes, energy, work=None):
        self.suffixes = suffixes
        self.energy = energy
        self.work = work
        if work is not None:
            work.fits += 1
        self.numerators, self.denominator = fit_filter(suffixes.values[0][energy])
        self.correlations = [
            sum(a * b for a, b in zip(self.numerators, self.numerators[j:]))
            for j in range(len(self.numerators))
        ]
        self.words = []
        self.mass_checks = 0
        self.retained = [0] * (suffixes.case.degree + 1)
        self.leaf_checks = 0
        self.root_mass = self.mass(0, energy, 0)

    def mass(self, depth, remaining, residue):
        if self.work is not None:
            if depth == 0:
                self.work.root_scores += 1
            else:
                self.work.child_masses += 1
        suffixes = self.suffixes
        case = suffixes.case
        row = suffixes.values[depth][remaining]
        phase = case.step * residue % case.prime
        total = self.correlations[0] * row[0]
        for j in range(1, len(row)):
            total += (2 * self.correlations[j] *
                      suffixes.cosine(j * phase % case.prime) * row[j])
        result = total / (self.denominator * self.denominator)
        if not result.is_finite() or not result.rad() < arb(1) / 8:
            raise MorePrecisionNeeded
        self.mass_checks += 1
        return result

    def run(self, *, first_witness=False):
        case = self.suffixes.case
        # A positive native shell is a union of free signed rotation orbits.
        if self.root_mass.upper() < 2 * case.degree:
            return
        pending = [((), self.energy, 0, self.root_mass)]
        while pending:
            prefix, remaining, residue, mass = pending.pop()
            if mass.upper() < 1:
                continue
            depth = len(prefix)
            self.retained[depth] += 1
            if remaining == 0 or depth == case.degree:
                self.leaf_checks += 1
                if remaining == 0 and residue == 0:
                    self.words.append(prefix + (0,) * (case.degree - depth))
                    if first_witness:
                        return
                continue
            axis = self.suffixes.axes[depth]
            limit = isqrt(remaining)
            # Reverse insertion gives lexicographic depth-first traversal.
            for digit in range(limit, -limit - 1, -1):
                energy = remaining - digit * digit
                label = (residue + axis * digit) % case.prime
                child_mass = self.mass(depth + 1, energy, label)
                pending.append((prefix + (digit,), energy, label, child_mass))


def select(case, precision=128):
    """Return the first occupied shell and all its words, or exhaust the cap."""
    if precision < 2:
        raise ValueError("precision must be at least two bits")
    while True:
        with ctx.workprec(precision):
            try:
                data = FourierSuffixes(case)
                shells = []
                for energy in range(1, case.energy_cap + 1):
                    search = ShellSearch(data, energy)
                    search.run()
                    shells.append(search)
                    if search.words:
                        break
                return precision, data.transitions, shells
            except MorePrecisionNeeded:
                precision *= 2


@dataclass
class InputSelection:
    menu: list
    length: int
    caps: list
    precision: int
    work: SelectionWork
    shells: list
    root_scores: list


def select_input(n, p, omega, precision=128, *, first_witness=False):
    """Choose filters and advance dyadic caps, listing all minima by default."""
    if precision < 2:
        raise ValueError("precision must be at least two bits")
    menu = carrier_menu(n, p, omega)
    length = min(p, max(1, 4 * (p.bit_length() - 1)))
    cap = 1
    caps = [cap]
    shells, scores, tables = [], [], []
    work = SelectionWork()
    while True:
        with ctx.workprec(precision):
            if not tables:
                for g in menu:
                    table = FourierSuffixes(Instance(n, p, omega, g, cap, length))
                    work.suffix_updates += table.transitions
                    work.zero_digit_copies += n * (cap + 1) * length
                    tables.append(table)
            else:
                for table in tables:
                    previous = table.transitions
                    first_energy = len(table.values[-1])
                    table.extend(cap)
                    work.suffix_updates += table.transitions - previous
                    work.zero_digit_copies += n * (cap + 1 - first_energy) * length
            try:
                for e in range(len(shells) + 1, cap + 1):
                    candidates = [ShellSearch(table, e, work) for table in tables]
                    # The dyadic upper endpoints can be compared even for overlaps.
                    bounds = [c.root_mass.upper().fmpq() for c in candidates]
                    chosen = min(zip(bounds, candidates), key=lambda pair: (
                        pair[0], pair[1].suffixes.case.step))[1]
                    chosen.run(first_witness=first_witness)
                    shells.append(chosen)
                    scores.append(bounds)
                    if chosen.words:
                        return InputSelection(menu, length, caps, precision,
                                              work, shells, scores)
            except MorePrecisionNeeded:
                precision *= 2
                tables = []
                continue
        cap *= 2
        caps.append(cap)


def square_shapes(energy, slots, lower=1):
    """Nondecreasing positive magnitudes with the given energy."""
    if energy == 0:
        yield ()
    elif slots:
        for digit in range(lower, isqrt(energy) + 1):
            for rest in square_shapes(energy - digit * digit, slots - 1, digit):
                yield (digit,) + rest


def reference(case, energy):
    """Independent enumeration by support, magnitudes and signs."""
    histogram = Counter()
    words = set()
    for shape in square_shapes(energy, case.degree):
        orders = sorted(set(permutations(shape)))
        for locations in combinations(range(case.degree), len(shape)):
            for magnitudes in orders:
                for signs in product((-1, 1), repeat=len(shape)):
                    signed = tuple(a * b for a, b in zip(magnitudes, signs))
                    label = sum(a * pow(case.root, i, case.prime)
                                for a, i in zip(signed, locations)) % case.prime
                    histogram[label] += 1
                    if label == 0:
                        word = [0] * case.degree
                        for i, a in zip(locations, signed):
                            word[i] = a
                        words.add(tuple(word))
    return histogram, words


def shell_record(search):
    return {
        "energy": search.energy, "certified_Z": search.root_mass.str(12),
        "mass_checks": search.mass_checks, "retained_prefixes": sum(search.retained),
        "leaf_checks": search.leaf_checks,
    }


def verified_witness(search):
    """Check the physical equations and, from degree four, the exact fiber price."""
    case = search.suffixes.case
    witness = search.words[0]

    def check_word(word):
        if len(word) != case.degree or search.energy <= 0 or sum(x*x for x in word) != search.energy:
            raise AssertionError("word has incorrect dimension or squared energy")
        if sum(x * pow(case.root, i, case.prime) for i, x in enumerate(word)) % case.prime:
            raise AssertionError("word violates the native congruence")

    for word in search.words:
        check_word(word)
    report = {"witness": list(witness)}
    if case.degree >= 4:
        gauge, target = gaussian_target(case.prime, case.root, witness)
        fiber_energy, even, odd = price(case.degree // 2, gauge, target, nonzero=True)
        lift = tuple(digit for pair in zip(even, odd) for digit in pair)
        check_word(lift)
        if fiber_energy != search.energy or gaussian_target(case.prime, case.root, lift) != (gauge, target):
            raise AssertionError("fiber price or reconstructed Gaussian target disagrees")
        report.update(gauge=gauge, gaussian_target=list(target), fiber_energy=fiber_energy)
    return report


def verify_selection(precision, shells):
    """Check every selected shell and its mass independently of the search."""
    records = []
    with ctx.workprec(precision):
        for search in shells:
            case = search.suffixes.case
            histogram, expected = reference(case, search.energy)
            if set(search.words) != expected or len(search.words) != len(expected):
                raise AssertionError("the prefix search and signed-support enumeration differ")
            # Check Z from the squared complex filter, without the suffix recurrence.
            direct = arb(0)
            for label, count in histogram.items():
                phase = (acb(2 * (case.step * label % case.prime)) / case.prime).exp_pi_i()
                amplitude = acb(0)
                for coefficient in reversed(search.numerators):
                    amplitude = amplitude * phase + coefficient
                direct += count * abs(amplitude / search.denominator) ** 2
            if not direct.overlaps(search.root_mass):
                raise AssertionError("independent enclosure of Z disagrees")
            if max(search.retained) * 3 > 4 * search.root_mass.upper():
                raise AssertionError("retained-prefix mass budget exceeded")
            records.append({
                **shell_record(search), "ambient_words": sum(histogram.values()),
                "native_words": len(expected),
            })
    return records


def replay(case):
    precision, transitions, shells = select(case)
    records = verify_selection(precision, shells)
    if shells[-1].energy != case.energy_cap:
        raise AssertionError("fixture minimum disagrees with the explicit replay cap")
    return {
        "degree": case.degree, "prime": case.prime, "root": case.root,
        "step": case.step, "AP_length": case.length, "Arb_bits": precision,
        "suffix_digit_frequency_updates": transitions,
        "shells": records, **verified_witness(shells[-1]),
    }


def input_report(n, p, omega, *, first_witness=False, check_reference=False):
    if first_witness and check_reference:
        raise ValueError("the all-words reference check requires complete enumeration")
    result = select_input(n, p, omega, first_witness=first_witness)
    if check_reference:
        records = verify_selection(result.precision, result.shells)
    else:
        records = [shell_record(shell) for shell in result.shells]
    for record, shell in zip(records, result.shells):
        record["words_found"] = len(shell.words)
    for record, shell, scores in zip(records, result.shells, result.root_scores):
        winner = min(zip(scores, result.menu))
        if winner[1] != shell.suffixes.case.step:
            raise AssertionError("chosen step did not have the least certified upper mass")
        record["selected_step"] = winner[1]
    work = result.work
    return {
        "degree": n, "prime": p, "root": omega, "carrier_menu": result.menu,
        "AP_length": result.length, "caps": result.caps, "Arb_bits": result.precision,
        "suffix_digit_frequency_updates": work.suffix_updates,
        "suffix_zero_digit_copies": work.zero_digit_copies,
        "all_suffix_frequency_updates": work.suffix_updates + work.zero_digit_copies,
        "Gram_fits": work.fits,
        "root_score_queries": work.root_scores, "child_mass_queries": work.child_masses,
        "total_mass_queries": work.root_scores + work.child_masses,
        "shells": records, "minimum": result.shells[-1].energy,
        "all_minima_listed": not first_witness, **verified_witness(result.shells[-1]),
    }


def replay_input(n, p, omega):
    return input_report(n, p, omega, check_reference=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("explicit", "input-only"))
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--case", choices=("all", *CASES), default="all")
    group.add_argument("--instance", type=int, nargs=3, metavar=("N", "P", "OMEGA"),
                       help="solve a native instance without exhaustive reference enumeration")
    parser.add_argument("--first-witness", action="store_true",
                        help="stop after one minimum in the input-only search")
    options = parser.parse_args()
    if options.instance:
        if options.mode == "explicit":
            parser.error("--instance uses the input-only selector")
        print(json.dumps(input_report(*options.instance, first_witness=options.first_witness)))
    else:
        if options.first_witness and options.mode != "input-only":
            parser.error("--first-witness requires --instance or --mode input-only")
        for name, case in CASES.items():
            if options.case in ("all", name):
                if options.mode == "input-only":
                    result = input_report(case.degree, case.prime, case.root,
                                          first_witness=options.first_witness,
                                          check_reference=not options.first_witness)
                else:
                    result = replay(case)
                print(json.dumps(result))
