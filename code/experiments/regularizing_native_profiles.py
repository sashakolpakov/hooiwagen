"""Recover a native word through a singular full-rank field chart.

The chart below was constructed on the known energy-seven fixture. The finite
readout does not receive its covering parameter or a shortest-word direction.
"""

from math import comb, gcd

from flint import fmpz_mod_poly_ctx
from foreign_pair_field_line import ROOT, I, P
from projective_edge_votes import (
    ONE,
    ZERO,
    ball,
    divide,
    gaussians,
    price_flat,
    residue,
)

CAP = 7
DEGREE = 6
LIFT_DIGITS = 3


def forms():
    """Write p^(6d) h(T/p^d), all even, with full span over Q(i)."""
    fixture = ((-1, -1), (-1, -1), (0, 1), (1, -1))
    result = []
    for site, (real, imag) in enumerate(fixture):
        row = [(0, 0)] * (DEGREE + 1)
        scale = P ** (DEGREE * LIFT_DIGITS)
        row[0] = scale * (real - (site > 0)), scale * imag
        if site > 0:
            row[2 * site] = P ** ((DEGREE - 2 * site) * LIFT_DIGITS), 0
        result.append(row)
    assert result[0][0] != (0, 0) and all(result[j][2 * j] != (0, 0) for j in (1, 2, 3))
    return result


def lift_gaussian_root(digits):
    lift, modulus = I, P
    for _ in range(1, digits):
        correction = (lift * lift + 1) // modulus
        lift += modulus * (-correction * pow(2 * lift, -1, P) % P)
        modulus *= P
    assert (lift * lift + 1) % modulus == 0
    return lift, modulus


def local_rows(rows, center, power, lift, modulus):
    raw = [
        [
            (
                sum(
                    comb(i, j) * (a + lift * b) * center ** (i - j)
                    for i, (a, b) in enumerate(row)
                    if i >= j
                )
                * power**j
            )
            % modulus
            for j in range(DEGREE + 1)
        ]
        for row in rows
    ]
    content = gcd(modulus, *(coefficient for row in raw for coefficient in row))
    assert content < modulus
    ring = fmpz_mod_poly_ctx(P)
    return content, [
        ring([coefficient // content for coefficient in row]) for row in raw
    ]


def modular_slots():
    rows = forms()
    lift, modulus = lift_gaussian_root(DEGREE * LIFT_DIGITS + 2)
    # The second chart is the one with reciprocal parameter of positive valuation.
    queue = [(rows, 0, 1, None), ([row[::-1] for row in rows], 0, 1, 0)]
    tested = []
    profiles = set()
    while queue:
        chart, center, power, allowed = queue.pop(0)
        content, polys = local_rows(chart, center, power, lift, modulus)
        native = sum((int(pow(ROOT, j, P)) * poly for j, poly in enumerate(polys)))
        assert native
        roots = sorted(int(root) for root, _ in native.roots())
        holes = 0
        good = 0
        for root in roots:
            if allowed is not None and root != allowed:
                continue
            values = tuple(int(poly(root)) for poly in polys)
            if any(values):
                pivot = next(v for v in values if v)
                profiles.add(tuple((v * pow(pivot, -1, P)) % P for v in values))
                good += 1
            else:
                holes += 1
                queue.append((chart, center + power * root, power * P, None))
        tested.append((power, content, holes, good))
    return profiles, tested


def exact_ratios(profile):
    pivot = next(j for j, v in enumerate(profile) if v)
    alphabet = tuple(gaussians(CAP))
    residues = {(a, b, d): (a + I * b) % P for a, b, d in alphabet}
    ratios = []
    searched = 0
    for j, reading in enumerate(profile):
        if j == pivot:
            ratios.append(ONE)
            continue
        found = set()
        for left in alphabet:
            a, b, d = left
            assert d == 1
            for right in alphabet:
                searched += 1
                c, e, d = right
                assert d == 1
                if a * a + b * b + c * c + e * e > CAP or right == ZERO:
                    continue
                if residues[left] * profile[pivot] % P == reading * residues[right] % P:
                    found.add(divide(left, right))
        assert len(found) <= 1
        if not found:
            return None, searched
        ratios.append(next(iter(found)))
    return tuple((pivot, value) for value in ratios), searched


def main():
    assert P > CAP**2
    profiles, cells = modular_slots()
    words = set()
    ratios_tested = 0
    line_trials = 0
    for profile in profiles:
        ratios, count = exact_ratios(profile)
        ratios_tested += count
        if ratios is not None:
            line_trials += 1
            found, _, _ = price_flat(ratios, CAP)
            words.update(found)
    reference = [(energy, word) for energy, word in ball(CAP)]
    original = {word for energy, word in reference if energy and not residue(word)}
    assert len(original) == 16 and words <= original and len(words) == 4
    assert all(sum(x * x for x in word) == CAP for word in original)
    assert len(reference) == 12369 and len(profiles) == 3
    assert sum(holes for _, _, holes, _ in cells) == LIFT_DIGITS
    assert sum(good for _, _, _, good in cells) == 6
    assert len(cells) == 5 and ratios_tested == 2205 and line_trials == 1
    print("Disk scale, removed content, base points, regular roots:", cells)
    print(
        f"{len(profiles)} finite projective profiles, {ratios_tested} bounded pair trials, "
        f"{line_trials} exact field lines, {len(words)}/{len(original)} shortest words."
    )


if __name__ == "__main__":
    main()
