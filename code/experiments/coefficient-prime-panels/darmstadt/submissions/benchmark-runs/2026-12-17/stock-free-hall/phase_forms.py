"""Exact phase readouts for signed and ordinary coefficient cycles."""
from flint import fmpz_poly
import numpy as np


def negacyclic_phase(row):
    """Evaluate the negacyclic correlation by multiplying reversed coefficients."""
    row = list(map(int, row))
    n = len(row)
    product = fmpz_poly(row) * fmpz_poly(row[::-1])
    grade = int(product[n - 1])
    best_grade, shift = grade, 0
    for k in range(1, n):
        correlation = int(product[n - 1 + k] - product[k - 1])
        candidate_q = 2 * (grade - abs(correlation))
        candidate_shift = k if correlation > 0 else k + n
        if 0 < candidate_q < best_grade or (
            candidate_q == best_grade and shift and candidate_shift < shift
        ):
            best_grade, shift = candidate_q, candidate_shift
    if shift == 0:
        return row, ['rotate', 0]
    k = shift % n
    rotated = [-x for x in row[-k:]] + row[:-k]
    sign = -1 if shift < n else 1
    return [x + sign*y for x, y in zip(row, rotated)], ['two rotations', 0, -1, shift]

def omitted_coordinate_phase(row, twice=False):
    """Recover physical grades in the cyclic representative modulo all ones."""
    p = len(row) + 1
    order = 2*p if twice else p
    extended = [int(v)*(-1 if twice and j % 2 else 1) for j, v in enumerate(row)] + [0]
    omitted = extended[::-1]
    total = sum(extended)
    product = fmpz_poly(extended) * fmpz_poly(omitted)
    square = int(product[p - 1])
    cyclic = [square] + [int(product[p - 1 + k] + product[k - 1]) for k in range(1, p)]
    best = min((square - 2*total*x + p*x*x, 0, i, 0) for i, x in enumerate(omitted))
    limit = int(np.iinfo(np.int64).max)
    use_i64 = 16*p*max(map(abs, extended))**2 < limit
    if use_i64:
        repeated = np.asarray(omitted + omitted, dtype=np.int64)
        first = repeated[:p]
    for mode, sign in ((1, -1), (2, 1)):
        for k in range(order):
            relative_sign = -sign if twice and k % 2 else sign
            shift = k % p
            constant = 2*(square + relative_sign*cyclic[shift])
            linear = -2*total*(1 + relative_sign)
            if use_i64:
                values = first + relative_sign*repeated[shift:shift + p]
                grades = constant + values*(p*values + linear)
                grades[grades <= 0] = limit
                i = int(grades.argmin())
                least = int(grades[i])
                if least == limit:
                    continue
            else:
                least = None
                for position, x in enumerate(omitted):
                    value = x + relative_sign*omitted[(position + shift) % p]
                    score = constant + value*(p*value + linear)
                    if score > 0 and (least is None or score < least):
                        i, least = position, score
                if least is None:
                    continue
            best = min(best, (least, mode, i, (i + k) % order))

    def materialize(shift):
        sh = shift % p
        rotated = extended[-sh:] + extended[:-sh] if sh else extended
        tail = rotated[-1]
        return [(x - tail)*(-1 if twice and (j + shift) % 2 else 1)
                for j, x in enumerate(rotated[:-1])]

    _, mode, i, j = best
    word = materialize(i)
    if mode == 0:
        return word, ['rotate', i]
    sign = -1 if mode == 1 else 1
    return [x + sign*y for x, y in zip(word, materialize(j))], ['two rotations', i, sign, j]
