"""Scratch high-height exact open minimum with an independent level-set audit."""

from fractions import Fraction

from canonical_gaussian_tail_cost import cd, raw_representative


def nearest_box(representative, a, b):
    """Continuous solution of the tridiagonal open sum of squares."""
    rank = len(representative) - 1
    diagonal = [Fraction(a * a + b * b) for _ in range(rank)]
    right = [
        Fraction(b * representative[i + 1] - a * representative[i]) for i in range(rank)
    ]
    cross = -a * b
    for i in range(1, rank):
        ratio = cross / diagonal[i - 1]
        diagonal[i] -= ratio * cross
        right[i] -= ratio * right[i - 1]
    centers = [Fraction(0)] * rank
    later = Fraction(0)
    for i in reversed(range(rank)):
        center = (right[i] - cross * later) / diagonal[i]
        centers[i] = later = center
    radius = Fraction(rank, 2)
    boxes = []
    for center in centers:
        lo, hi = center - radius, center + radius
        boxes.append(
            range(
                cd(lo.numerator, lo.denominator),
                hi.numerator // hi.denominator + 1,
            )
        )
    return boxes


def minimum(representative, a, b):
    boxes = nearest_box(representative, a, b)
    layer = {0: (0, 1, ())}
    edges = 0
    for digit, coordinates in zip(representative, [*boxes, range(1)]):
        new = {}
        for prev, (cost, mass, history) in layer.items():
            for current in coordinates:
                score = cost + (digit + a * current - b * prev) ** 2
                edges += 1
                record = new.get(current)
                if record is None or score < record[0]:
                    new[current] = score, mass, (*history, current)
                elif score == record[0]:
                    new[current] = score, mass + record[1], record[2]
        layer = new
    grade, count, carry = layer[0]
    return grade, count, carry, edges


def emitted(representative, carry, a, b):
    return tuple(
        digit + a * c - b * prior
        for digit, c, prior in zip(representative, carry, (0, *carry[:-1]))
    )


def exact_level_set_audit(representative, carry, a, b, grade):
    rank = len(representative) - 1
    for mask in range(1, 1 << rank):
        for sign in (-1, 1):
            shifted = tuple(
                x + sign * bool(mask >> i & 1) if i < rank else x
                for i, x in enumerate(carry)
            )
            assert sum(x * x for x in emitted(representative, shifted, a, b)) >= grade


def main():
    n = 11
    a = 2**160 + 1
    b = a - 1
    incident = [(a // 2 + (j * 5 + 1), -a // 2 - (j * 7 + 2)) for j in range(n)]
    weights = [a**j * b ** (n - 1 - j) for j in range(n)]
    target = tuple(sum(w * x for w, x in zip(weights, row)) for row in zip(*incident))
    representative = raw_representative(target, n, a, b)
    final = []
    total, count, checked = 0, 1, 0
    for row in zip(*representative):
        grade, number, carry, edges = minimum(row, a, b)
        result = emitted(row, carry, a, b)
        assert sum(x * x for x in result) == grade
        exact_level_set_audit(row, carry, a, b, grade)
        final.append(result)
        total += grade
        count *= number
        checked += edges
    assert tuple(sum(w * x for w, x in zip(weights, row)) for row in final) == target
    old_bound = total // (a * a - b * b)
    assert old_bound > 2**158
    print(
        f"{a.bit_length()}-bit bases, {n} packets, {target[0].bit_length()}-bit target, "
        f"{total.bit_length()}-bit minimum; previous squared radius has {old_bound.bit_length()} bits."
    )
    print(
        f"{checked} min-plus transitions, {count} minima, both independent level-set certificates verified."
    )


if __name__ == "__main__":
    main()
