"""Price a square grid of closed disks in one nearest-plane query.

The centers are t + sqrt(3)*(j1+i*j2), with |j1|,|j2| <= H. A hit includes
its grid indices and its original native word. The zero word has its own
status. Run directly for replays, or pass a native triple and a rational
complex center. Requires python-flint.
"""

import argparse
from fractions import Fraction
import json
from math import lcm

from flint import arb, ctx, fmpz_mat

from archimedean_conductor_shear import (
    NearestPlane, construct, dot, evaluate, multiply, native_ball, small_at_other_places,
)
from archimedean_target_disk import ball, integral_approximation


def conjugate(coefficients):
    return [coefficients[0], *[-x for x in coefficients[:0:-1]]]


def disk_comparison(z, place, center, index, scale):
    """Sign of |tau(z)-t-sqrt(3)*(j1+i*j2)|²-1/K²; zero includes equality."""
    m = len(z)
    i_sign = 1 if place % 4 == 1 else -1
    difference = list(z)
    difference[0] -= center[0]
    difference[m // 2] -= i_sign * center[1]
    j1, j2 = index
    gaussian = [0] * m
    gaussian[0], gaussian[m // 2] = j1, i_sign * j2
    constant = multiply(difference, conjugate(difference))
    constant[0] += 3 * (j1*j1 + j2*j2) - Fraction(1, scale*scale)
    product = multiply(difference, conjugate(gaussian))
    radical = [-x-y for x, y in zip(product, conjugate(product))]
    # sqrt(3) is outside every dyadic cyclotomic field (3 ramifies in Q(sqrt(3))).
    if not any(constant) and not any(radical):
        return 0
    denominator = lcm(*(x.denominator for x in constant + radical))
    a = [int(x * denominator) for x in constant]
    b = [int(x * denominator) for x in radical]
    bits = (sum(map(abs, a)) + 2 * sum(map(abs, b))).bit_length() + 48
    while True:
        with ctx.workprec(bits):
            root = arb(3).sqrt()
            value = sum((ar + root*br) * (arb(place*i)/m).cos_pi()
                        for i, (ar, br) in enumerate(zip(a, b)))
            if value < 0:
                return -1
            if value > 0:
                return 1
        bits *= 2


class GridDecoder:
    """Precompute the augmented lattice once for a fixed shear and place."""

    def __init__(self, point_decoder, place, all_residues=False):
        self.point = point_decoder
        self.m = m = len(point_decoder.w)
        if m < 4 or m & (m-1) or not (1 <= place < m and place % 2):
            raise ValueError("expected an odd place in a dyadic half-degree of at least four")
        if not small_at_other_places(point_decoder.w, place, 2):
            raise ValueError("the supplied shear is not small at the other places")
        self.place = place
        h = 1 << (3*m // 16)
        k = 1 << (m * (m + 6 + point_decoder.bound.bit_length()))
        if all_residues:
            h = 1 << point_decoder.p.bit_length()
            k *= (h + 1)**m
        self.limit, self.scale = h, k
        self.denominator = d = 1 << (64*h*(m+4)).bit_length()

        # Store D times the graph in integers. The initial identity columns
        # recover (z,j1,j2) from a lattice point. Their extra norm and the
        # rounding errors together perturb the unscaled graph by less than 1/4.
        with ctx.workprec((d*k).bit_length() + 2*m.bit_length() + 48):
            real_axis, imag_axis = [], []
            for i in range(m):
                sine, cosine = (arb(place*i)/m).sin_cos_pi()
                real_axis.append(integral_approximation(d*k*cosine))
                imag_axis.append(integral_approximation(d*k*sine))
            projector = [integral_approximation(
                d * (int(i == 0) - 2*(arb(place*i)/m).cos_pi()/m))
                for i in range(m)]
            radical_axis = integral_approximation(d*k*arb(3).sqrt())

        self.graph = []
        for i in range(m+2):
            payload = [int(i == j) for j in range(m+2)]
            if i < m:
                good = [projector[abs(i-j)] for j in range(m)]
                index_part = [0, 0]
                weighted = [real_axis[i], imag_axis[i]]
            else:
                good = [0] * m
                index_part = [(d//h)*int(i == m+j) for j in range(2)]
                weighted = [-radical_axis*int(i == m+j) for j in range(2)]
            self.graph.append(payload + good + index_part + weighted)

        p, theta = point_decoder.p, point_decoder.omega**2
        basis = [[p] + [0]*(m+1)]
        for j in range(1, m):
            basis.append([-pow(theta, j, p)] + [int(i == j) for i in range(1, m)] + [0, 0])
        basis.extend([[0]*m + [1, 0], [0]*m + [0, 1]])
        self.plane = NearestPlane(fmpz_mat(basis) * fmpz_mat(self.graph))
        error = d * 3 * (point_decoder.bound+1)
        if min(self.plane.lengths) <= 4*error**2:
            raise ArithmeticError("augmented basis does not certify the decoding radius")

    def decode(self, real, imag):
        """Price all grid indices simultaneously and distinguish a zero-only hit."""
        real, imag = Fraction(real), Fraction(imag)
        m, k = self.m, self.scale
        denominator = 512*(m+4)**2*k
        bits = denominator.bit_length() + 4*m.bit_length() + 64
        bits += max(abs(real.numerator).bit_length(), abs(imag.numerator).bit_length())
        with ctx.workprec(bits):
            coordinates = []
            for i in range(m):
                sine, cosine = (arb(self.place*i)/m).sin_cos_pi()
                value = 2*denominator*(ball(real)*cosine + ball(imag)*sine)/m
                coordinates.append(Fraction(integral_approximation(value), denominator))
        # Use the same rounded graph on the projected center. Applying an
        # unrounded map here would introduce an error proportional to |t|.
        coordinates.extend([0, 0])
        target = [dot(coordinates, column) for column in zip(*self.graph)]
        residual = self.plane.residual(target)
        payload = [x-y for x, y in zip(target[:m+2], residual[:m+2])]
        if any(x.denominator != 1 for x in payload):
            raise ArithmeticError("nearest-plane payload is not integral")
        z = list(map(int, payload[:m]))
        index = tuple(map(int, payload[m:]))
        if max(map(abs, index)) > self.limit:
            return dict(status="empty")
        comparison = disk_comparison(z, self.place, (real, imag), index, k)
        if comparison > 0:
            return dict(status="empty")
        fiber = self.point.decode(z)
        if fiber["status"] not in ("unique bounded word", "zero only"):
            return dict(status="empty")
        return dict(status=fiber["status"], index=index, boundary=comparison == 0,
                    energy=fiber["energy"], word=fiber["word"])

    def decode_residue_centers(self, real, imag, multiplier=1):
        """Select from all p centers tagged by the odd child's actual residue."""
        p = self.point.p
        if self.limit < p // 2:
            raise ValueError("construct a grid covering all centered residues")
        result = self.decode(real, imag)
        if result["status"] == "empty":
            return result
        residue = evaluate(result["word"][1::2], self.point.omega**2, p)
        tag = (multiplier * residue + p // 2) % p - p // 2
        if result["index"] != (tag, 0):
            return dict(status="empty")
        return result


def center_for_hit(z, place, index, scale):
    """Make a rational test query enclosing a chosen embedding at a chosen index."""
    m = len(z)
    denominator = 16 * scale
    bits = denominator.bit_length() + max(abs(x).bit_length() for x in z) + 4*m.bit_length() + 64
    with ctx.workprec(bits):
        real, imag = -arb(3).sqrt()*index[0], -arb(3).sqrt()*index[1]
        for i, coefficient in enumerate(z):
            sine, cosine = (arb(place*i)/m).sin_cos_pi()
            real += coefficient*cosine
            imag += coefficient*sine
        return tuple(Fraction(integral_approximation(x*denominator), denominator)
                     for x in (real, imag))


def replay(n, p, omega, bound, place):
    point, _ = construct(n, p, omega, bound, place)
    grid = GridDecoder(point, place)
    count = 0
    for word in native_ball(n, p, omega, bound):
        z = [a+c for a, c in zip(word[::2], multiply(point.w, word[1::2]))]
        # Only the rational center is supplied to the decoder.
        index = (grid.limit, -grid.limit) if count % 2 == 0 else (-1, 1)
        center = center_for_hit(z, place, index, grid.scale)
        result = grid.decode(*center)
        assert result["status"] == "unique bounded word" and not result["boundary"]
        assert tuple(result["word"]) == word and result["index"] == index
        assert grid.decode(center[0] + Fraction(4, grid.scale), center[1])["status"] == "empty"
        count += 1
    assert count and grid.decode(0, 0)["status"] == "zero only"
    assert grid.decode(Fraction(1, 2), 0)["status"] == "empty"
    zero_boundary = grid.decode(Fraction(1, grid.scale), 0)
    assert zero_boundary["status"] == "zero only" and zero_boundary["boundary"]
    return dict(degree=n, prime=p, cap=bound, place=place, disks_per_query=(2*grid.limit+1)**2,
                positive_grids=count, shifted_empty_grids=count, input_only_empty_grids=1,
                zero_only_grids=2)


def rational_boundary_replay():
    # An input-only Gaussian target. i maps to omega^(n/2) modulo the prime.
    n, p, omega, place = 8, 17, 3, 1
    gaussian_real = -((pow(omega, n//2, p) + p//2) % p - p//2)
    bound = 1 + gaussian_real**2
    point, _ = construct(n, p, omega, bound, place)
    grid = GridDecoder(point, place)
    radius = Fraction(1, grid.scale)
    for offset in (0, radius):
        result = grid.decode(gaussian_real + offset, 1)
        assert result["status"] == "unique bounded word" and result["index"] == (0, 0)
        assert result["energy"] == bound and result["boundary"] == bool(offset)
    assert grid.decode(gaussian_real + radius + radius**2, 1)["status"] == "empty"
    return dict(degree=n, prime=p, input_only_center=[gaussian_real, 1], energy=bound,
                nonzero_boundary_hits=1, just_outside_empty_grids=1)


def residue_replay():
    n, p, omega, bound = 8, 97, 8, 4
    point, _ = construct(n, p, omega, bound)
    grid = GridDecoder(point, 1, all_residues=True)
    count = 0
    for word in native_ball(n, p, omega, bound):
        residue = evaluate(word[1::2], omega**2, p)
        tag = (residue + p // 2) % p - p // 2
        z = [a+c for a, c in zip(word[::2], multiply(point.w, word[1::2]))]
        center = center_for_hit(z, 1, (tag, 0), grid.scale)
        assert tuple(grid.decode_residue_centers(*center)["word"]) == word
        assert tag and grid.decode_residue_centers(*center, multiplier=-1)["status"] == "empty"
        count += 1
    return dict(degree=n, residue_centers_per_query=p, recovered=count,
                incorrect_tag_queries_rejected=count)


def reference64():
    """Price a translation seeded by the previously verified degree-64 word."""
    n, p, omega = 64, 67073, 1266
    word = [0] * n
    for i, value in ((0, -1), (18, -1), (41, -1), (44, 1)):
        word[i] = value
    assert evaluate(word, omega, p) == 0
    point, _ = construct(n, p, omega, 4)
    grid = GridDecoder(point, 1, all_residues=True)
    residue = evaluate(word[1::2], omega**2, p)
    tag = (residue + p // 2) % p - p // 2
    z = [a + c for a, c in zip(word[::2], multiply(point.w, word[1::2]))]
    translation = center_for_hit(z, 1, (tag, 0), grid.scale)
    result = grid.decode_residue_centers(*translation)
    assert result["word"] == word and result["energy"] == 4
    assert grid.decode_residue_centers(*translation, multiplier=-1)["status"] == "empty"
    return dict(degree=n, residue_centers_per_query=p, recovered_tag=tag,
                energy=result["energy"], translation_source="known reference word")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs=3, type=int, metavar=("N", "P", "ROOT"))
    parser.add_argument("--bound", type=int, default=4)
    parser.add_argument("--place", type=int, default=1)
    parser.add_argument("--center", nargs=2, type=Fraction, metavar=("REAL", "IMAG"))
    parser.add_argument("--residue-multiplier", type=int,
                        help="price centers indexed by this multiple of the odd-child residue")
    parser.add_argument("--reference64", action="store_true", help="run the larger known-word replay")
    args = parser.parse_args()
    if args.reference64:
        if (args.native or args.center is not None or args.residue_multiplier is not None
                or args.bound != 4 or args.place != 1):
            parser.error("use --reference64 on its own")
        result = reference64()
    elif args.native:
        if args.center is None:
            parser.error("--native requires a rational --center")
        try:
            point, _ = construct(*args.native, args.bound, args.place)
            tagged = args.residue_multiplier is not None
            grid = GridDecoder(point, args.place, all_residues=tagged)
            if tagged:
                result = dict(residue_centers=point.p, answer=grid.decode_residue_centers(
                    *args.center, multiplier=args.residue_multiplier))
            else:
                result = dict(disks_per_query=(2*grid.limit+1)**2, answer=grid.decode(*args.center))
        except ValueError as exc:
            parser.error(str(exc))
    else:
        if args.center is not None or args.bound != 4 or args.place != 1 or args.residue_multiplier is not None:
            parser.error("supply --native for a custom center, cap, or place")
        result = [replay(8, 97, 8, 4, 1), replay(16, 97, 19, 3, 3),
                  rational_boundary_replay(), residue_replay()]
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
