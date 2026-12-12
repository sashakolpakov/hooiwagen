"""Exclude nonzero native words throughout a diamond of rational grid translations.

The test uses only the half-degree, split prime, energy cap and rational input.
It minimizes a weighted one-norm on a rank-three rational lattice. Neither the
shear nor the augmented grid basis is constructed for an input query.
"""
import argparse
from fractions import Fraction
from itertools import product
import json
from math import isqrt, lcm

from flint import fmpz, fmpz_mat


def grid_parameters(m, p, bound, all_residues):
    """The H and integer K^(1/m) used by archimedean_target_grid.GridDecoder."""
    if m < 4 or m & (m - 1) or p <= 2 or p % (4 * m) != 1 or not fmpz(p).is_prime():
        raise ValueError("expected a dyadic half-degree >= 4 and a prime p = 1 mod 4m")
    if bound < 1:
        raise ValueError("the energy cap must be a positive integer")
    h = 1 << (3 * m // 16)
    root = 1 << (m + 6 + bound.bit_length())
    if all_residues:
        h = 1 << p.bit_length()
        root *= h + 1
    return h, root


def minimum_one_norm(weight, scale, real, imag):
    """Exactly minimize weight |D|+|P|+|Q|+K(|D Re t-P|+|D Im t-Q|)."""
    weight, real, imag = map(Fraction, (weight, real, imag))
    if weight <= 0 or scale < 1:
        raise ValueError("positive weight and positive integer scale required")
    denominator = lcm(weight.denominator, real.denominator, imag.denominator)
    rows = [[int(denominator * weight), 0, 0, int(denominator * scale * real),
             int(denominator * scale * imag)],
            [0, denominator, 0, -denominator * scale, 0],
            [0, 0, denominator, 0, -denominator * scale]]
    basis = fmpz_mat(rows)
    reduced, change = basis.lll(delta=0.99, eta=0.51, gram="exact", transform=True)
    assert change * basis == reduced and abs(change.det()) == 1
    reduced_rows = [list(map(int, row)) for row in reduced.tolist()]
    change_rows = [list(map(int, row)) for row in change.tolist()]
    radius = sum(map(abs, reduced_rows[0]))
    inverse = (reduced * reduced.transpose()).inv()
    limits = []
    for i in range(3):
        value = inverse[i, i]
        limits.append(isqrt((radius * radius * int(value.numerator)) // int(value.denominator)))
    best = None
    tested = 0
    for coefficients in product(*(range(-limit, limit + 1) for limit in limits)):
        if not any(coefficients):
            continue
        tested += 1
        length = sum(abs(sum(k * a for k, a in zip(coefficients, col))) for col in zip(*reduced_rows))
        params = tuple(sum(k * a for k, a in zip(coefficients, col)) for col in zip(*change_rows))
        if next(x for x in params if x) < 0:
            params = tuple(-x for x in params)
        candidate = (length, params)
        if best is None or candidate < best:
            best = candidate
    length, (d, a, b) = best
    assert length <= radius
    optimum = Fraction(length, denominator)
    assert optimum == weight * abs(d) + abs(a) + abs(b) + scale * (abs(d*real-a) + abs(d*imag-b))
    return optimum, (d, a, b), {"coefficient_bounds": limits, "nonzero_tuples_tested": tested}


def distance_squared_to_diamond(real, imag, radius):
    """Exact minimum of the squared Euclidean norm over the translated one-norm ball."""
    real, imag, radius = map(Fraction, (real, imag, radius))
    if radius < 0:
        raise ValueError("the diamond radius must be nonnegative")
    large, small = sorted((abs(real), abs(imag)), reverse=True)
    if radius >= large + small:
        return Fraction(0)
    if radius <= large - small:
        return (large - radius) ** 2 + small ** 2
    return (large + small - radius) ** 2 / 2


def uniform_radius(root, squared_denominator, weight):
    """Largest integer r >= 0 with (weight+1)r < K^(1/m)/sqrt(m+3H²)."""
    factor = weight + 1
    numerator = (root * factor.denominator) ** 2
    denominator = squared_denominator * factor.numerator ** 2
    return isqrt((numerator - 1) // denominator)


def rational_cut(m, p, bound, real, imag, radius=0, all_residues=False):
    """Price the whole union; an undecided result makes no assertion about existence."""
    real, imag, radius = map(Fraction, (real, imag, radius))
    if radius < 0:
        raise ValueError("the diamond radius must be nonnegative")
    h, root = grid_parameters(m, p, bound, all_residues)
    scale = root ** m
    squared_denominator = m + 3 * h * h
    base_weight = Fraction(5 * (isqrt(bound - 1) + 1), 4) + 2
    # The worst one-norm residual anywhere in the diamond adds exactly K|D|r.
    weight = base_weight + scale * radius
    length, (d, a, b), counts = minimum_one_norm(weight, scale, real, imag)
    gaussian_exclusion = 25 * m * bound < 16 * (m - 2) * p
    separated = length * length * squared_denominator < root * root
    result = {"half_degree": m, "prime": p, "energy_cap": bound, "all_residues": all_residues,
              "grid_limit": h, "grid_scale_bits": scale.bit_length(),
              "grid_scale_mth_root": root, "separation_squared_denominator": squared_denominator,
              "diamond_radius_in_disk_radii": str(scale * radius),
              "base_weight": str(base_weight), "minimum_one_norm": str(length),
              "D_P_Q": [d, a, b], "strict_separation": separated,
              "gaussian_exclusion": gaussian_exclusion,
              "uniform_simultaneous_height": uniform_radius(root, squared_denominator, weight),
              "counts": counts, "status": "undecided", "nonzero_excluded": False}
    if not separated:
        return result
    # When D=0 every nonzero tuple costs at least 1+K, above separation.
    assert d > 0
    # Grid separation forces J=0 and D*tau(z)=a+ib for any affordable hit.
    # A Gaussian algebraic integer has integral real and imaginary coordinates.
    result["nonzero_excluded"] = True
    result["status"] = "empty"
    if a % d or b % d:
        return result
    x, y = a // d, b // d
    if distance_squared_to_diamond(real - x, imag - y, radius) * scale * scale > 1:
        return result
    if not (x or y):
        result["status"] = "zero only"
    elif not gaussian_exclusion and (x * x + y * y) % p == 0:
        # The place determines the presentation of i, but its norm is unchanged.
        result["status"] = "Gaussian candidate"
        result["nonzero_excluded"] = False
    return result


def small_norm_audit():
    """Compare reduced-coordinate enumeration to exhaustive original triples."""
    cases = tuples = 0
    for scale in (2, 7, 13):
        for weight in (Fraction(2), Fraction(9, 2)):
            for real, imag in ((0, 0), (Fraction(1, 2), Fraction(-2, 3)),
                               (Fraction(-7, 3), Fraction(11, 5)), (2, -1)):
                optimum, _, _ = minimum_one_norm(weight, scale, real, imag)
                upper = min(1 + scale, weight + scale * (abs(real) + abs(imag)))
                d_limit, pq_limit = int(upper / weight), int(upper)
                reference = None
                for d in range(d_limit + 1):
                    for a in range(-pq_limit, pq_limit + 1):
                        slack = pq_limit - abs(a)
                        for b in range(-slack, slack + 1):
                            if not (d or a or b):
                                continue
                            tuples += 1
                            value = (weight * d + abs(a) + abs(b)
                                     + scale * (abs(d * real - a) + abs(d * imag - b)))
                            if reference is None or value < reference:
                                reference = value
                assert reference == optimum
                cases += 1
    return {"instances": cases, "original_triples_tested": tuples}


def winning_translation_test():
    """Construct a witnessed disk at a nonzero grid index, only for testing false cuts."""
    from archimedean_conductor_shear import construct, evaluate, multiply, native_ball
    from archimedean_target_grid import center_for_hit, disk_comparison

    n, p, omega, bound, place = 8, 97, 8, 4, 1
    m = n // 2
    point, _ = construct(n, p, omega, bound, place)
    h, root = grid_parameters(m, p, bound, False)
    scale = root ** m
    words = list(native_ball(n, p, omega, bound))
    word = words[0]
    assert evaluate(word, omega, p) == 0
    z = [a + v for a, v in zip(word[::2], multiply(point.w, word[1::2]))]
    index = (1, -1)
    center = center_for_hit(z, place, index, scale)
    assert disk_comparison(z, place, center, index, scale) <= 0
    answer = rational_cut(m, p, bound, *center)
    assert answer["gaussian_exclusion"] and not answer["strict_separation"]
    assert answer["status"] == "undecided"
    images = [(any(w), [a + v for a, v in zip(w[::2], multiply(point.w, w[1::2]))])
              for w in [(0,) * n, *words]]
    point_centers = [(0, 0), (Fraction(1, scale), 0), (Fraction(1, 2), 0),
                     (Fraction(1, 3), Fraction(-1, 5)), (4, 1)]
    disk_tests = 0
    for target in point_centers:
        certified = rational_cut(m, p, bound, *target)
        observed = set()
        for nonzero, payload in images:
            for j in product(range(-h, h + 1), repeat=2):
                disk_tests += 1
                if disk_comparison(payload, place, target, j, scale) <= 0:
                    observed.add(nonzero)
        assert certified["nonzero_excluded"] and True not in observed
        assert certified["status"] == ("zero only" if observed else "empty")
    return {"degree": n, "energy": sum(x*x for x in word), "word": word, "index": index,
            "status": answer["status"], "minimum_one_norm": answer["minimum_one_norm"],
            "counts": answer["counts"], "independent_point_cuts": len(point_centers),
            "physical_word_disk_tests": disk_tests}


def replay():
    stats = []
    for n, p, bound in ((64, 67073, 4), (128, 4294968833, 6)):
        for all_residues in (False, True):
            answer = rational_cut(n // 2, p, bound, Fraction(1, 2), 0, all_residues=all_residues)
            assert answer["status"] == "empty" and answer["D_P_Q"] == [2, 1, 0]
            stats.append({"degree": n, "bound": bound, "all_residues": all_residues,
                          "simultaneous_height": answer["uniform_simultaneous_height"],
                          "scale_bits": answer["grid_scale_bits"]})
    m, p, bound = 32, 67073, 4
    _, root = grid_parameters(m, p, bound, False)
    scale = root ** m
    center = (Fraction(1, 2) + Fraction(1, 8 * scale), Fraction(1, 16 * scale))
    near = rational_cut(m, p, bound, *center)
    assert near["status"] == "empty" and near["D_P_Q"] == [2, 1, 0]
    assert Fraction(near["minimum_one_norm"]) == Fraction(83, 8)
    wide = rational_cut(m, p, bound, Fraction(1, 2), 0, Fraction(1 << 25, scale))
    assert wide["status"] == "empty" and wide["nonzero_excluded"]
    huge = rational_cut(m, p, bound, Fraction(1, 2), 0, 1)
    assert not huge["strict_separation"] and huge["status"] == "undecided"
    boundary = rational_cut(m, p, bound, Fraction(2, scale), 0, Fraction(1, scale))
    adjacent = rational_cut(m, p, bound, Fraction(2, scale) + Fraction(1, scale**2), 0,
                            Fraction(1, scale))
    assert boundary["status"] == "zero only" and adjacent["status"] == "empty"
    assert distance_squared_to_diamond(Fraction(3), Fraction(2), Fraction(3)) == 2
    # This known Gaussian word has norm p. Its cap violates the Gaussian exclusion.
    candidate = rational_cut(4, 17, 17, 4, 1)
    assert not candidate["gaussian_exclusion"] and candidate["status"] == "Gaussian candidate"
    return {"uniform_exact_rational_centers": stats, "degree_64_near_half": {
                "denominator_bits": [x.denominator.bit_length() for x in center],
                "D_P_Q": near["D_P_Q"], "minimum_one_norm": near["minimum_one_norm"],
                "status": near["status"], "counts": near["counts"]},
            "degree_64_diamond_about_half": {
                "radius_in_disk_radii": wide["diamond_radius_in_disk_radii"],
                "minimum_one_norm": wide["minimum_one_norm"], "status": wide["status"],
                "nonzero_excluded_throughout": wide["nonzero_excluded"], "counts": wide["counts"]},
            "radius_one_status": huge["status"], "boundary_statuses": [boundary["status"], adjacent["status"]],
            "nonexcluded_gaussian_status": candidate["status"],
            "genuine_winning_translation": winning_translation_test(),
            "independent_minimum_checks": small_norm_audit()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parameters", nargs=3, type=int, metavar=("M", "P", "B"),
                        help="half-degree, split prime, energy cap")
    parser.add_argument("--center", nargs=2, type=Fraction, metavar=("REAL", "IMAG"))
    parser.add_argument("--radius", type=Fraction, default=Fraction(0), help="one-norm translation radius")
    parser.add_argument("--all-residues", action="store_true", help="use the enlarged grid parameters")
    args = parser.parse_args()
    if args.parameters is None:
        if args.center is not None or args.radius or args.all_residues:
            parser.error("a custom query requires --parameters")
        result = replay()
    else:
        if args.center is None:
            parser.error("a custom query requires --center")
        try:
            result = rational_cut(*args.parameters, *args.center, args.radius, args.all_residues)
        except ValueError as exc:
            parser.error(str(exc))
    print(json.dumps(result, indent=2))
