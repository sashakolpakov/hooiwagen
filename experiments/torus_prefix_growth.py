"""Keep independent, budget-feasible Newton prefixes in a finite character algebra.

A character is represented by its nonzero values on the supplied abstract
generators. Distinct tuples describe distinct characters; their coefficients
are linearly independent as functions on the generated group. Character
multiplication is componentwise multiplication in F_p. No group elements or
exponent vectors are enumerated.

At a group element producing digit indices a with nonzero denominators, the Newton function of
prefix a is nonzero. Every earlier prefix in descending lexicographic order
vanishes there: its first different index is larger than the corresponding
index of a. Thus elimination retains the actual prefix at every level, even
with arbitrary digit costs, since all costs are nonnegative. A retained row
can correspond to an unrealized digit tuple. The caller checks the full words.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from operator import index


@dataclass(frozen=True)
class Prefix:
    indices: tuple
    labels: tuple
    energy: int


@dataclass
class LevelStats:
    position: int
    tested: int = 0
    energy_pruned: int = 0
    retained: int = 0
    columns: int = 0
    peak_terms: int = 0
    character_products: int = 0
    elimination_updates: int = 0


@dataclass(frozen=True)
class PrefixResult:
    status: str
    prefixes: tuple
    levels: tuple
    reason: str | None = None


class _CapReached(Exception):
    pass


def _accumulate(poly, key, increment, p):
    coefficient = (poly.get(key, 0) + increment) % p
    if coefficient:
        poly[key] = coefficient
    else:
        poly.pop(key, None)


def _parse_forms(forms, p, generator_count):
    if generator_count is not None:
        generator_count = index(generator_count)
        if generator_count < 0:
            raise ValueError("generator_count must be nonnegative")
    result = []
    for form in forms:
        poly = {}
        entries = form.items() if isinstance(form, Mapping) else form
        for character, coefficient in entries:
            key = tuple(index(value) % p for value in character)
            if generator_count is None:
                generator_count = len(key)
            if len(key) != generator_count or 0 in key:
                raise ValueError("character tuples must have consistent length and nonzero entries")
            _accumulate(poly, key, index(coefficient), p)
        result.append(dict(sorted(poly.items())))
    return result, (1,) * (generator_count or 0)


def _parse_alphabets(alphabets, p):
    result = []
    for alphabet in alphabets:
        digits = [(index(value) % p, index(cost), label) for value, cost, label in alphabet]
        if len({value for value, _, _ in digits}) != len(digits):
            raise ValueError("values within an alphabet must be distinct modulo p")
        if any(cost < 0 for _, cost, _ in digits):
            raise ValueError("digit energy must be nonnegative")
        result.append(digits)
    return result


def _check_size(size, cap, reason):
    if cap is not None and size > cap:
        raise _CapReached(reason)


def _track_poly(poly, stats, cap):
    stats.peak_terms = max(stats.peak_terms, len(poly))
    _check_size(len(poly), cap, "intermediate polynomial exceeds cap")


def _next_newton(raw, factor, identity, p, stats, cap):
    """Multiply an actual prefix function by the next Newton factor."""
    result = {}
    constant = factor.get(identity, 0)
    if constant:
        result = {key: (constant * c) % p for key, c in raw.items()}
        _track_poly(result, stats, cap)
    for form_key, form_coefficient in factor.items():
        if form_key == identity:
            continue
        for raw_key, raw_coefficient in raw.items():
            key = tuple((a*b) % p for a, b in zip(raw_key, form_key))
            _accumulate(result, key, form_coefficient * raw_coefficient, p)
            stats.character_products += 1
            _track_poly(result, stats, cap)
    return result


def _insert(raw, pivots, p, stats, cap):
    """Reduce a copy. Descendants must use the original Newton function."""
    reduced = raw.copy()
    while reduced:
        pivot = min(reduced)
        coefficient = reduced[pivot]
        if pivot not in pivots:
            inverse = pow(coefficient, -1, p)
            pivots[pivot] = {key: c*inverse % p for key, c in reduced.items()}
            return True
        for key, c in pivots[pivot].items():
            _accumulate(reduced, key, -coefficient*c, p)
            stats.elimination_updates += 1
            _track_poly(reduced, stats, cap)
    return False


def price_prefixes(p, forms, alphabets, budget, *, denominators=None, generator_count=None, cap=None):
    """Return candidate full prefixes and a diagnostic record for each reached level.

    The caller supplies a prime p. Each form maps character tuples to integral
    coefficients, or supplies an iterable of (character, coefficient) pairs.
    For a constant term use the all-ones tuple. Optional denominators are a
    list of forms in the same format. At a covered group element, all these
    denominators are nonzero and the digit is numerator/denominator. The
    default uses constant one in each position. Each alphabet is an ordered
    iterable of (value, energy, label) triples. Distinctness is modulo p;
    ordering concerns indices, not labels, field residues or energy. Costs are
    nonnegative integers. If supplied, generator_count fixes the tuple length.

    A COMPLETE search has status 'complete'. Its .prefixes records carry
    .indices, .labels and .energy. They include every covered word of energy
    at most budget, and require the caller's original feasibility check.
    The empty input has the single empty prefix of energy zero.

    A positive cap bounds completed Newton factors, intermediate product and
    elimination sizes during arithmetic
    and the number of distinct columns in the generated feasible rows of any
    one level. Crossing either limit returns 'unknown', a reason, the partial
    level statistics, and no full prefixes. The field prime is an input
    hypothesis; this routine does not perform a primality test.
    """
    p, budget = index(p), index(budget)
    if p < 2 or budget < 0:
        raise ValueError("require p >= 2 and a nonnegative energy budget")
    if cap is not None:
        cap = index(cap)
        if cap < 1:
            raise ValueError("cap must be positive")
    numerators = list(forms)
    positions = len(numerators)
    if denominators is None:
        forms, identity = _parse_forms(numerators, p, generator_count)
        denominators = [{identity: 1}] * positions
    else:
        denominators = list(denominators)
        if len(denominators) != positions:
            raise ValueError("supply one denominator for every numerator")
        all_forms, identity = _parse_forms(numerators + denominators, p, generator_count)
        forms, denominators = all_forms[:positions], all_forms[positions:]
    alphabets = _parse_alphabets(alphabets, p)
    if len(forms) != len(alphabets):
        raise ValueError("supply one form and one alphabet for every position")

    frontier = [(Prefix((), (), 0), {identity: 1})]
    levels = []
    try:
        for position, (form, digits) in enumerate(zip(forms, alphabets)):
            stats = LevelStats(position)
            levels.append(stats)
            columns = set()
            pivots = {}
            factors = {}
            next_frontier = []
            for parent, parent_raw in frontier:
                feasible = [j for j, (_, cost, _) in enumerate(digits)
                            if parent.energy + cost <= budget]
                stats.energy_pruned += len(digits) - len(feasible)
                if not feasible:
                    continue
                raw = parent_raw
                next_eligible = 0
                candidates = []
                # Build by increasing index to reuse the product. Process the
                # candidates in reverse to keep descending lexicographic order.
                for j in range(feasible[-1] + 1):
                    if j == feasible[next_eligible]:
                        candidates.append((j, raw))
                        next_eligible += 1
                    if j != feasible[-1]:
                        if j not in factors:
                            factor = form.copy()
                            for key, coefficient in denominators[position].items():
                                _accumulate(factor, key, -digits[j][0] * coefficient, p)
                            _track_poly(factor, stats, cap)
                            factors[j] = factor
                        raw = _next_newton(raw, factors[j], identity, p, stats, cap)
                for j, raw in reversed(candidates):
                    stats.tested += 1
                    _track_poly(raw, stats, cap)
                    for key in raw:
                        columns.add(key)
                        stats.columns = len(columns)
                        _check_size(stats.columns, cap, "level character columns exceed cap")
                    if _insert(raw, pivots, p, stats, cap):
                        _, cost, label = digits[j]
                        child = Prefix(parent.indices + (j,), parent.labels + (label,),
                                       parent.energy + cost)
                        next_frontier.append((child, raw))
                        stats.retained += 1
            frontier = next_frontier
            if not frontier:
                break
    except _CapReached as error:
        return PrefixResult("unknown", (), tuple(levels), str(error))
    return PrefixResult("complete", tuple(record for record, _ in frontier), tuple(levels))
