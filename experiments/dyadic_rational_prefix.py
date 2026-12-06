#!/usr/bin/env python3
"""Retain every dyadic output of a univariate rational map, allowing extras.

The search never enumerates parameters.  Its external domain consists of
parameters where the written denominators are nonzero and all outputs lie
in Z_2.  The finite parameter loops below are independent checks only.

Each prefix indicator has one integer-polynomial numerator and a common
integer-polynomial denominator.  Keep a basis of the numerator module over
Z_(2), chosen from actual prefixes.  Relations with odd denominators preserve
odd evaluations; an ordinary rational basis need not do so.  Requires flint.
"""

from dataclasses import dataclass
import json
from math import factorial
from time import perf_counter

from flint import fmpq_mat, fmpz_poly


X = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


def valuation(integer):
    """v_2 of a nonzero integer."""
    integer = abs(int(integer))
    if not integer:
        raise ValueError("zero has no finite valuation")
    return (integer & -integer).bit_length() - 1


def rational_valuation(value):
    return valuation(value.p) - valuation(value.q)


def dyadic_reduce(numerator, denominator, bits):
    """Reduce an integral dyadic rational, cancelling even denominators exactly."""
    numerator, denominator = int(numerator), int(denominator)
    if bits < 1 or denominator == 0:
        raise ValueError("positive precision and nonzero denominator required")
    power = valuation(denominator)
    if numerator % (1 << power):
        raise ValueError("the rational value is outside Z_2")
    modulus = 1 << bits
    return ((numerator >> power)
            * pow(denominator >> power, -1, modulus)) % modulus


@dataclass(frozen=True)
class RationalMap:
    numerator: fmpz_poly
    denominator: fmpz_poly

    def __post_init__(self):
        if self.denominator.is_zero():
            raise ValueError("identically zero denominator")

    def at(self, parameter, bits):
        return dyadic_reduce(self.numerator(parameter),
                             self.denominator(parameter), bits)

    def bit_factors(self, bit):
        """Integer numerators for bit 0/1, with a shared denominator.

        Lucas' identity binom(y, 2^bit) mod 2 reads that bit for y in Z_2.
        The same identity follows for all Z_2 by continuity from integers.
        """
        count = 1 << bit
        numerator = ONE
        for value in range(count):
            numerator *= self.numerator - value * self.denominator
        denominator = factorial(count) * self.denominator**count
        return (denominator - numerator, numerator), denominator


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(reduced.ncols()) if reduced[i, j])
            for i in range(rank)]


def coefficient_matrix(records):
    degree = max(int(poly.degree()) for _, poly in records)
    return fmpq_mat([[int(poly[j]) for j in range(degree + 1)]
                     for _, poly in records])


def retain_basis(records, dyadic=True):
    """Return ORIGINAL records forming a Z_(2)-module basis (or Q control).

    Replacing row i when a candidate has a coefficient of negative valuation
    lowers the valuation of an integer basis minor.  This terminates, and then
    all candidates are Z_(2)-combinations of the retained original records.
    """
    records = [record for record in records if not record[1].is_zero()]
    if not records:
        return [], 0
    matrix = coefficient_matrix(records)
    selected = pivot_columns(matrix.transpose())
    columns = pivot_columns(fmpq_mat([
        [matrix[i, j] for j in range(matrix.ncols())] for i in selected]))
    projected = fmpq_mat([[matrix[i, j] for j in columns]
                          for i in range(matrix.nrows())])
    exchanges = 0
    previous = None
    while True:
        square = fmpq_mat([[matrix[i, j] for j in columns] for i in selected])
        current = rational_valuation(square.det())
        if previous is not None:
            assert current < previous  # A nonzero INTEGER minor bounds the loop.
        previous = current
        coordinates = projected * square.inv()
        bad = next(((row, col) for row in range(coordinates.nrows())
                    for col in range(coordinates.ncols())
                    if coordinates[row, col]
                    and rational_valuation(coordinates[row, col]) < 0), None)
        if not dyadic or bad is None:
            break
        row, col = bad
        selected[col] = row
        exchanges += 1
    if dyadic:
        assert all(not value or rational_valuation(value) >= 0
                   for row in range(coordinates.nrows())
                   for value in [coordinates[row, col]
                                 for col in range(coordinates.ncols())])
    return [records[i] for i in selected], exchanges


@dataclass
class PrefixResult:
    records: list
    denominator: fmpz_poly
    widths: list
    exchanges: int
    degree_bound: int

    def labels(self):
        return {label for label, _ in self.records}


def candidate_prefixes(maps, bits, dyadic=True):
    """Superset of output bit words; no parameter domain is supplied or scanned."""
    if bits < 1:
        raise ValueError("positive precision required")
    records, common = [((), ONE)], ONE
    widths, exchanges, bound = [], 0, 0
    for image in maps:
        for bit in range(bits):
            factors, denominator = image.bit_factors(bit)
            candidates = [(label + (digit,), poly * factor)
                          for label, poly in records
                          for digit, factor in enumerate(factors)]
            common *= denominator
            bound += max(int(factor.degree()) for factor in factors)
            records, steps = retain_basis(candidates, dyadic)
            widths.append(len(records))
            exchanges += steps
            assert len(records) <= bound + 1
    assert len({label for label, _ in records}) == len(records)
    return PrefixResult(records, common, widths, exchanges, bound)


def bit_word(outputs, bits):
    return tuple((value >> j) & 1 for value in outputs for j in range(bits))


def check_domain(maps, bits, parameters, result):
    """Independent actual-domain audit, including evaluation of full indicators."""
    actual = set()
    for parameter in parameters:
        word = bit_word([image.at(parameter, bits) for image in maps], bits)
        actual.add(word)
        assert word in result.labels()
        # Common denominators can have arbitrarily large even factors here.
        denominator = result.denominator(parameter)
        for label, numerator in result.records:
            parity = dyadic_reduce(numerator(parameter), denominator, 1)
            assert parity == int(label == word)
    return actual


def run_fixture(name, maps, bits, domain):
    result = candidate_prefixes(maps, bits)
    actual = check_domain(maps, bits, domain, result)
    return {"name": name, "bits": bits, "actual": len(actual),
            "retained": len(result.records),
            "spurious_on_checked_domain": len(result.labels() - actual),
            "widths": result.widths, "DVR_exchanges": result.exchanges,
            "degree_bound": result.degree_bound}


def replay():
    started = perf_counter()
    triangular = [RationalMap(X, ONE), RationalMap(X * (X - 1), 2 * ONE)]
    fixtures = [run_fixture("triangular", triangular, 3, range(-16, 17))]

    # A very deep cancellation at the excluded pole x=1.  The domain is external
    # and the prefix algorithm is unchanged by the size of these parameters.
    depth = 80
    pole_maps = [RationalMap(X**2 - 1, 2 * (X - 1)),
                 RationalMap(X - 1, (1 << depth) * ONE)]
    domain = [1 + (1 << depth) * a for a in range(-8, 10) if a]
    fixtures.append(run_fixture("80_bit_pole_cancellation", pole_maps, 3, domain))
    assert any(valuation(abs(int(pole_maps[0].denominator(a)))) >= 84
               for a in domain)

    # The first rational basis in the same deterministic prefix order loses (2,3).
    rational = candidate_prefixes(triangular, 2, dyadic=False)
    correct = candidate_prefixes(triangular, 2)
    lost = bit_word((2, 3), 2)  # Attained at the actual parameter x=6.
    assert [image.at(6, 2) for image in triangular] == [2, 3]
    assert lost not in rational.labels() and lost in correct.labels()
    actual = check_domain(triangular, 2, range(8), correct)
    rational_loss = len(actual - rational.labels())
    assert rational_loss > 0

    # Zero, duplicate, poles and nonintegral-output guards do not need inverses.
    constants = [RationalMap(fmpz_poly([]), ONE), RationalMap(X, ONE),
                 RationalMap(X, ONE)]
    fixtures.append(run_fixture("zero_and_duplicate", constants, 2, range(-4, 5)))
    for numerator, denominator in [(1, 2), (0, 0)]:
        try:
            dyadic_reduce(numerator, denominator, 3)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid rational accepted")
    try:
        pole_maps[0].at(1, 3)
    except ValueError:
        pass
    else:
        raise AssertionError("written pole must remain excluded")

    print(json.dumps({"status": "PASS", "fixtures": fixtures,
                      "rational_basis_control": {
                          "bits": 2, "actual": len(actual),
                          "lost_actual_words": rational_loss,
                          "explicit_lost_output": [2, 3], "parameter": 6},
                      "scope": "all admissible outputs retained; extras allowed; "
                               "finite domains used only for independent checks",
                      "seconds": round(perf_counter() - started, 3)}, indent=2))


if __name__ == "__main__":
    replay()
