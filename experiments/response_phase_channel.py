"""Exact Pell response phases and the Bell/QFT shift marginal.

The quotient is Z^2/(3 D2), of order18. Every scalar is computed in
Q[zeta12]=Q[X]/(X^4-X^2+1), with Fraction coefficients and no floats.
This checks one specific response-phase/shift-fusion proposal. It is not
a no-go theorem for quantum algorithms or for measurements retaining
and using both the shift and the Fourier character.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import hashlib
import json
import time

from arithmetic_descent import PLUS, MINUS, quartic_gram
from box_union import identity, matmul, transpose
from periodic_response import matrix, mv, nearest_coset, quad


@dataclass(frozen=True)
class C12:
    """Coefficients of 1,z,z^2,z^3, where z^4=z^2-1 and z=e^(pi i/6)."""
    coefficients: tuple

    def __post_init__(self):
        if len(self.coefficients) != 4:
            raise ValueError("Q(zeta12) uses four coefficients")
        object.__setattr__(self, "coefficients", tuple(map(Q, self.coefficients)))

    @staticmethod
    def coerce(value):
        return value if isinstance(value, C12) else C12((Q(value), 0, 0, 0))

    def __add__(self, other):
        other = C12.coerce(other)
        return C12(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return C12(tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + (-C12.coerce(other))

    def __mul__(self, other):
        other = C12.coerce(other)
        result = [Q(0)] * 7
        for i, a in enumerate(self.coefficients):
            if a:
                for j, b in enumerate(other.coefficients):
                    if b:
                        result[i + j] += a * b
        for i in range(6, 3, -1):
            result[i - 2] += result[i]
            result[i - 4] -= result[i]
        return C12(tuple(result[:4]))

    __rmul__ = __mul__

    def __truediv__(self, rational):
        rational = Q(rational)
        if not rational:
            raise ZeroDivisionError
        return C12(tuple(x / rational for x in self.coefficients))

    def conjugate(self):
        return sum((a * ROOTS[(-i) % 12] for i, a in enumerate(self.coefficients)), ZERO)

    def norm_squared(self):
        answer = self * self.conjugate()
        assert answer.is_nonnegative_real()
        return answer

    def real_coordinates(self):
        """The real subfield has the exact coordinates a+b*sqrt(3)."""
        a, twice_b, zero, minus_b = self.coefficients
        assert zero == 0 and twice_b == -2 * minus_b
        return a, -minus_b

    def is_nonnegative_real(self):
        a, b = self.real_coordinates()
        if b >= 0:
            return a >= 0 or 3 * b * b >= a * a
        return a >= 0 and a * a >= 3 * b * b

    def json(self):
        return [[x.numerator, x.denominator] for x in self.coefficients]


ZERO, ONE, ZETA = C12((0, 0, 0, 0)), C12((1, 0, 0, 0)), C12((0, 1, 0, 0))
ROOTS = [ONE]
for _ in range(11):
    ROOTS.append(ROOTS[-1] * ZETA)
ROOTS = tuple(ROOTS)
assert ROOTS[-1] * ZETA == ONE and ROOTS[6] == -ONE
assert ZETA * ROOTS[11] == ONE
assert all(ROOTS[k] != ONE for k in range(1, 12))
assert all(z.conjugate() * z == ONE for z in ROOTS)


GROUP = tuple(product(range(6), range(3)))
CHARACTERS = tuple(product(range(3), range(6)))
ORDER = len(GROUP)
CROSS = matrix(((2, -2), (2, 2)))
S0 = (3, 0)


def reduce_group(b):
    quotient, remainder = divmod(b[1], 3)
    return ((b[0] - 3 * quotient) % 6, remainder)


def add_group(a, b):
    return reduce_group((a[0] + b[0], a[1] + b[1]))


def char_exponent(character, b):
    k, ell = character
    return (2 * k * (b[0] - b[1]) + ell * (b[0] + b[1])) % 6


CHAR_VALUES = {character: {b: ROOTS[2 * char_exponent(character, b)] for b in GROUP}
               for character in CHARACTERS}


def response(j, b):
    target = tuple(-x / 3 for x in mv(CROSS, b))
    value, witness = nearest_coset((3, 3), target, ((1, 1),), ((j - sum(b)) % 2,))
    assert sum(witness) % 2 == (j - sum(b)) % 2
    assert value == 3 * sum((Q(x) - t) ** 2 for x, t in zip(witness, target))
    assert (3 * value).denominator == 1
    return value


def fourier(values):
    """Unnormalized transform: no square-root normalization is needed."""
    return {character: sum((values[b] * CHAR_VALUES[character][b].conjugate()
                            for b in GROUP), ZERO) for character in CHARACTERS}


def group_and_response_checks():
    assert ORDER == 18 and all(reduce_group(b) == b for b in GROUP)
    # The relation lattice has columns (6,0),(3,3), determinant18.
    periods = ((6, 0), (3, 3))
    for h in periods:
        assert reduce_group(h) == (0, 0)
        image = tuple(x / 3 for x in mv(CROSS, h))
        assert all(x.denominator == 1 for x in image)
        assert (sum(h) + sum(image)) % 2 == 0
    assert add_group(S0, S0) == (0, 0)
    for a, b in product(GROUP, repeat=2):
        reduced_sum = add_group(a, b)
        for character in CHARACTERS:
            assert char_exponent(character, reduced_sum) == (
                char_exponent(character, a) + char_exponent(character, b)) % 6
    signatures = {tuple(char_exponent(c, b) for b in GROUP) for c in CHARACTERS}
    assert len(signatures) == ORDER
    for c, d in product(CHARACTERS, repeat=2):
        inner = sum((ROOTS[2 * (char_exponent(c, b) - char_exponent(d, b)) % 12]
                     for b in GROUP), ZERO)
        assert inner == C12.coerce(ORDER if c == d else 0)
    costs = tuple({b: response(j, b) for b in GROUP} for j in (0, 1))
    for b in GROUP:
        assert costs[1][add_group(b, S0)] == costs[0][b]
        for h in periods:
            assert response(0, (b[0] + h[0], b[1] + h[1])) == costs[0][b]
            assert response(1, (b[0] + h[0], b[1] + h[1])) == costs[1][b]
    return costs


def shortest_projection_checks(costs):
    original = quartic_gram(3, 2)
    assert matmul(transpose(PLUS), PLUS) == original
    assert matmul(PLUS, MINUS) == matmul(MINUS, PLUS) == identity(4)
    assert matmul(transpose(MINUS), matmul(original, MINUS)) == identity(4)
    # These are ALL shortest vectors: the verified integral isometry sends
    # them bijectively to the eight Euclidean coordinate unit vectors.
    shortest = tuple(tuple(sign * MINUS[i][j] for i in range(4))
                     for j in range(4) for sign in (-1, 1))
    projections = set()
    for v in shortest:
        assert quad(original, v) == 1 and sum(v) % 2 == 1
        b = (v[1], v[3])
        assert Q(sum(x * x for x in b), 3) + response(1, b) == 1
        projections.add(reduce_group(b))
    assert len(projections) == 8 and S0 not in projections
    # Compute the minimum full energy over EVERY representative in each class.
    # b=s+3z with z in D2, so min qS(b)=3 dist(-s/3,D2)^2.
    class_minima = {}
    for s in GROUP:
        distance, _ = nearest_coset((1, 1), tuple(-Q(x, 3) for x in s), ((1, 1),), (0,))
        class_minima[s] = costs[1][s] + 3 * distance
    assert class_minima[S0] == 3
    assert {s for s in GROUP if class_minima[s] == 1} == projections
    assert min(class_minima.values()) == 1
    return shortest, tuple(sorted(projections)), class_minima


def phase_and_fourier_checks(costs, short_projections):
    records, phases = [], {}
    for label in range(12):
        functions = tuple({b: ROOTS[(label * int(3 * costs[j][b])) % 12] for b in GROUP}
                          for j in (0, 1))
        transforms = tuple(fourier(f) for f in functions)
        for j in (0, 1):
            assert sum((z.norm_squared() for z in functions[j].values()), ZERO) == C12.coerce(ORDER)
            assert sum((z.norm_squared() for z in transforms[j].values()), ZERO) == C12.coerce(ORDER ** 2)
        shifts = tuple(s for s in GROUP if all(functions[1][add_group(b, s)] == functions[0][b]
                                               for b in GROUP))
        assert S0 in shifts
        if label in (1, 2, 3, 5, 7, 9, 10, 11):
            assert shifts == (S0,)
        for character in CHARACTERS:
            assert transforms[0][character] == CHAR_VALUES[character][S0] * transforms[1][character]
        correlations = {}
        for s in GROUP:
            direct = sum((functions[0][b].conjugate() * functions[1][add_group(b, s)]
                          for b in GROUP), ZERO)
            spectral = sum((transforms[0][character].conjugate() * transforms[1][character]
                            * CHAR_VALUES[character][s] for character in CHARACTERS), ZERO) / ORDER
            assert direct == spectral
            correlations[s] = direct
        assert correlations[S0] == C12.coerce(ORDER)
        projective_shifts = tuple(s for s in GROUP
                                  if correlations[s].norm_squared() == C12.coerce(ORDER ** 2))
        if label == 1:
            assert projective_shifts == (S0,)
            assert all(correlations[s].norm_squared() != C12.coerce(ORDER ** 2)
                       for s in short_projections)
        records.append({"phase_label": label, "exact_translation_shifts": shifts,
                        "translation_shifts_up_to_global_phase": projective_shifts,
                        "nonzero_Fourier_labels": sum(z != ZERO for z in transforms[0].values()),
                        "all_parseval_translation_and_correlation_identities_passed": True,
                        "short_projection_correlations": [
                            {"shift": s, "correlation": correlations[s].json()} for s in short_projections]})
        phases[label] = functions
    return records, phases


def bell_qft_checks(phases, short_projections):
    """Exact joint probabilities after difference and QFT of the first register.

    p(s,chi)=|sum_b w0(b)w1(b+s)g0(b)g1(b+s)bar(chi(b))|^2
             / (18 Z0 Z1).
    Summing chi removes ALL phase dependence by character orthogonality.
    """
    weights = ({b: 1 + (b[0] + 2 * b[1]) % 3 for b in GROUP},
               {b: 1 + (2 * b[0] + b[1]) % 4 for b in GROUP})
    normalizers = tuple(sum(w * w for w in values.values()) for values in weights)
    classical = {s: Q(sum(weights[0][b] ** 2 * weights[1][add_group(b, s)] ** 2 for b in GROUP),
                       normalizers[0] * normalizers[1]) for s in GROUP}
    assert len(set(weights[0].values())) > 1 and len(set(weights[1].values())) > 1
    assert sum(classical.values()) == 1
    records, distributions = [], []
    for label in (1, 2):
        functions = phases[label]
        joint = {}
        for s in GROUP:
            amplitudes = {b: weights[0][b] * weights[1][add_group(b, s)] * functions[0][b]
                            * functions[1][add_group(b, s)] for b in GROUP}
            transformed = fourier(amplitudes)
            for character, amplitude in transformed.items():
                joint[(s, character)] = amplitude.norm_squared() / (ORDER * normalizers[0] * normalizers[1])
            marginal = sum((joint[(s, character)] for character in CHARACTERS), ZERO)
            assert marginal == C12.coerce(classical[s])
        assert sum(joint.values(), ZERO) == ONE
        assert all(p.is_nonnegative_real() for p in joint.values())
        distributions.append(joint)
        records.append({"phase_label": label,
                        "exact_joint_probabilities": [
                            {"shift": s, "character": c, "probability": joint[(s, c)].json()}
                            for s in GROUP for c in CHARACTERS],
                        "all_shift_marginals_equal_classical_and_total_is_one": True})
    assert distributions[0] != distributions[1]
    return {"integer_amplitude_weights": [{"b": b, "w0": weights[0][b], "w1": weights[1][b]}
                                          for b in GROUP],
            "squared_norms_Z0_Z1": normalizers,
            "shift_marginals": [{"shift": s,
                                  "probability": [classical[s].numerator, classical[s].denominator],
                                  "is_shortest_projection": s in short_projections,
                                  "is_response_translation_s0": s == S0} for s in GROUP],
            "total_shortest_projection_marginal": [
                sum(classical[s] for s in short_projections).numerator,
                sum(classical[s] for s in short_projections).denominator],
            "joint_character_statistics_depend_on_phases": True,
            "shift_statistics_independent_of_phases": True,
            "cases": records}


def main():
    started = time.monotonic()
    costs = group_and_response_checks()
    shortest, short_projections, class_minima = shortest_projection_checks(costs)
    phase_checks, phases = phase_and_fourier_checks(costs, short_projections)
    bell = bell_qft_checks(phases, short_projections)
    report = {"arithmetic": "Fraction coefficients in Q[X]/(X^4-X^2+1); no floating point",
              "quotient": "Z^2/(3 D2)", "group_order": ORDER,
              "representatives": GROUP, "characters": CHARACTERS,
              "response_table": [{"b": b, "three_r0": int(3 * costs[0][b]),
                                   "three_r1": int(3 * costs[1][b]),
                                   "minimum_parent_energy_in_class": [class_minima[b].numerator,
                                                                       class_minima[b].denominator]}
                                  for b in GROUP],
              "unit_isometry_shortest_vectors": shortest,
              "shortest_projections": short_projections,
              "phase_response_translation": S0,
              "translation_class_minimum_parent_energy": 3,
              "actual_parent_minimum_energy": 1,
              "phase_checks": phase_checks,
              "bell_qft": bell,
              "all_checks_passed": True,
              "scope": "This response-phase translation is not an optimum projection; forgetting the Fourier character leaves the classical shift marginal. No general quantum algorithm no-go is claimed.",
              "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "periodic_response_source_sha256": hashlib.sha256(
                  Path(__file__).with_name("periodic_response.py").read_bytes()).hexdigest(),
              "elapsed_seconds": round(time.monotonic() - started, 3)}
    destination = Path(__file__).with_suffix(".json")
    destination.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True, "group_order": ORDER, "phase_labels": 12,
                      "exact_joint_probabilities_checked": 2 * ORDER ** 2,
                      "phase_translation_minimum_energy": 3, "true_minimum_energy": 1,
                      "shift_marginals_phase_independent": True,
                      "elapsed_seconds": report["elapsed_seconds"]}))


if __name__ == "__main__":
    main()
