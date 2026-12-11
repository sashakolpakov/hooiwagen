"""Replay the 659-bit example for RECOVERING_THE_SMALLER_PRIME_CHECK_AND_ITS_METRIC.md.

Run with python3, python-flint and PARI/GP (gp on PATH). The field is
Z[X]/(X^4+1), the row has three lanes, and its suffix minors are rational
integers in this fixture. The reconstruction receives only the public check.
PARI replaces general Lenstra–Silverberg prescribed generation here: it finds
a principal generator in this fixed quartic field, then we adjust by the
explicit unit 1+sqrt(2) and verify its exact ideal and conjugate product.
Both 12-dimensional shortest shells are enumerated independently over Q.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
import subprocess

from flint import fmpz, fmpz_mat


@dataclass
class PublicCheck:
    prime: int
    root: int
    row: tuple


def planted_public_check():
    cofactor = 1714266900041
    side = 22 + 2 * cofactor * 100109
    constant = side**3 + side
    prime, remainder = divmod(constant**4 + 1, cofactor)
    assert remainder == 0
    return PublicCheck(prime, -constant % prime, (side**2 + 1, prime - side, 1))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def add_multiple(vector, direction, scale):
    return [x + scale * y for x, y in zip(vector, direction, strict=True)]


def ring_product(left, right):
    result = [0] * 4
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            degree = i + j
            result[degree % 4] += x * y if degree < 4 else -x * y
    return result


def lll_rows(rows):
    reduced = fmpz_mat(rows).lll().tolist()
    return [list(map(int, row)) for row in reduced if any(row)]


def residue_kernel(readings, pivot, prime):
    assert readings[pivot] == 1
    rows = []
    for i, value in enumerate(readings):
        row = [0] * len(readings)
        row[i] = 1
        row[pivot] = prime if i == pivot else -value % prime
        rows.append(row)
    return lll_rows(rows)


def gram_schmidt(rows):
    orthogonal, squared_lengths, coefficients = [], [], []
    for row in rows:
        vector = list(map(Fraction, row))
        projections = []
        for earlier, length in zip(orthogonal, squared_lengths, strict=True):
            coefficient = dot(row, earlier) / length
            projections.append(coefficient)
            vector = add_multiple(vector, earlier, -coefficient)
        orthogonal.append(vector)
        squared_lengths.append(dot(vector, vector))
        coefficients.append(projections)
    return orthogonal, squared_lengths, coefficients


def babai_residual(rows, target):
    orthogonal, lengths, _ = gram_schmidt(rows)
    residual = list(target)
    for i in reversed(range(len(rows))):
        coefficient = round(dot(residual, orthogonal[i]) / lengths[i])
        residual = add_multiple(residual, rows[i], -coefficient)
    return residual


def gauss_shortest(first, second, weight):
    def inner(u, v):
        return u[0] * v[0] + weight * u[1] * v[1]

    while True:
        if inner(first, first) > inner(second, second):
            first, second = second, first
        coefficient = round(Fraction(inner(first, second), inner(first, first)))
        if coefficient == 0:
            return first if first[0] > 0 else [-x for x in first]
        second = add_multiple(second, first, -coefficient)


def real_cofactor_candidates(public):
    prime = public.prime
    real_root = (public.root + pow(public.root, -1, prime)) % prime
    for stage in range(1, prime.bit_length() + 1):
        scale = 2**stage
        inverse_tolerance = 2**20 * scale**2
        weight = 2 * inverse_tolerance**2
        mean, lag = gauss_shortest([prime, 0], [-real_root, 1], weight)
        norm = mean**2 - 2 * lag**2
        cofactor, remainder = divmod(norm, prime)
        if remainder or not 3 <= cofactor <= scale**2 or cofactor % 8 != 1:
            continue
        if mean**2 + weight * lag**2 > (3 * scale * (isqrt(prime) + 1))**2:
            continue
        if ((mean + 2 * abs(lag)) * inverse_tolerance)**2 > norm * (inverse_tolerance + 1)**2:
            continue
        yield stage, cofactor, mean, lag


def prescribed_quartic_generators(public, prime, mean, lag):
    # Test both possible allocations of the real cofactor, then keep one
    # lexicographically canonical generator per successful root-of-unity orbit.
    program = f"""
conjugate(z) = subst(lift(z), x, root^-1);
constant(z) = polcoef(lift(z), 0);
{{
  field = x^4+1;
  root = Mod(x, field);
  realroot = root+root^-1;
  target = {mean}+({lag})*realroot;
  unit = 1+realroot;
  p = {public.prime};
  q = {prime};
  if (!isprime(p), error("public modulus is composite"));
  if (!isprime(q), quit);
  numberfield = bnfinit(field, 1);
  original = idealhnf(numberfield, p, root-{public.root});
  sites = polrootsmod(field, q);
  for (i=1, #sites,
    site = lift(sites[i]);
    if (subst(lift(target), x, Mod(site,q)) != 0, next);
    cofactor = idealhnf(numberfield, q, root-site);
    product = idealmul(numberfield, original, cofactor);
    seed = nfbasistoalg(numberfield, bnfisprincipal(numberfield,product,3)[2]);
    ratio = target/(seed*conjugate(seed));
    step = if (polcoef(lift(ratio),1)<0, 1/unit, unit);
    adjustment = 1;
    while (constant(adjustment*conjugate(adjustment)) < constant(ratio),
      adjustment *= step);
    generator = seed*adjustment;
    if (generator*conjugate(generator) != target, next);
    if (idealhnf(numberfield,generator) != product, error("wrong ideal"));
    for (j=0, 7,
      z = lift(generator*root^j);
      print(site," ",polcoef(z,0)," ",polcoef(z,1)," ",polcoef(z,2)," ",polcoef(z,3))));
}}
"""
    result = subprocess.run(
        ["gp", "-fq", "-s", "128M"], input=program, text=True, capture_output=True, check=True
    )
    if result.stderr.strip():
        raise RuntimeError(result.stderr.strip())
    best = {}
    for line in result.stdout.splitlines():
        site, *generator = map(int, line.split())
        if site not in best or generator > best[site]:
            best[site] = generator
    return best.items()


def recover_free_columns(public):
    readings = [pow(public.root, j, public.prime) for j in range(4)]
    basis = residue_kernel(readings, 0, public.prime)
    suffix = [babai_residual(basis, [label, 0, 0, 0]) for label in public.row]
    assert all(not any(value[1:]) for value in suffix), "fixture expects rational suffix minors"
    first, second, last = [value[0] for value in suffix]
    assert last == 1
    later = [0, 1, -second]
    earlier = [1, 0, -first]
    correction = round(Fraction(-dot(earlier, later), dot(later, later)))
    return [add_multiple(earlier, later, correction), later], correction


@dataclass
class Chart:
    cofactor: int
    site: int
    generator: list
    columns: list
    shear: list
    stage: int
    triangular_update: int

    def physical_image(self, coordinates):
        # Coordinates may also be multiplied by a common denominator.
        first, second, last = (coordinates[j : j + 4] for j in (0, 4, 8))
        free = [
            add_multiple(lane, ring_product(alpha, last), -1)
            for lane, alpha in zip((first, second), self.shear, strict=True)
        ]
        result = []
        for j in range(3):
            lane = [self.columns[0][j] * value for value in free[0]]
            lane = add_multiple(lane, free[1], self.columns[1][j])
            if j == 2:
                lane = add_multiple(lane, ring_product(self.generator, last), 1)
            result.extend(lane)
        return result

    def smaller_row(self):
        labels = [sum(c * self.site**j for j, c in enumerate(alpha)) for alpha in self.shear]
        return tuple(value % self.cofactor for value in labels) + (1,)


def axes(size, scale=1):
    return [[scale if row == col else 0 for col in range(size)] for row in range(size)]


def recover_chart(public):
    first_two, correction = recover_free_columns(public)
    first, second = first_two
    aa, ab, bb = dot(first, first), dot(first, second), dot(second, second)
    determinant = aa * bb - ab**2
    projection = [
        Fraction(bb * first[2] - ab * second[2], determinant),
        Fraction(aa * second[2] - ab * first[2], determinant),
    ]
    for stage, prime, mean, lag in real_cofactor_candidates(public):
        for site, generator in prescribed_quartic_generators(public, prime, mean, lag):
            shear = [[round(factor * value) for value in generator] for factor in projection]
            chart = Chart(prime, site, generator, first_two, shear, stage, correction)
            images = [chart.physical_image(axis) for axis in axes(12)]
            # Y^2=(pq)^(1/6). Gershgorin and a one-unit outward margin
            # certify the complete Gram sandwich with tolerance 1/(1000q).
            floor_scale = int(fmpz(public.prime * prime).root(6))
            row_errors = [
                sum(abs(dot(v, w) - (floor_scale if i == j else 0)) for j, w in enumerate(images))
                for i, v in enumerate(images)
            ]
            if (max(row_errors) + 1) * 1000 * prime < floor_scale:
                return chart
    raise ArithmeticError("no verified smaller metric was recovered")


def centered_lift(chart, label):
    prime = chart.cofactor
    last = [label * pow(chart.site, -j, prime) % prime for j in range(4)]
    lanes = [ring_product(alpha, last) for alpha in chart.shear] + [last]
    return tuple((value + prime // 2) % prime - prime // 2 for lane in lanes for value in lane)


def exact_first_shell(rows):
    """Fincke–Pohst with rational Gram–Schmidt and exact integer interval endpoints."""
    _, lengths, projections = gram_schmidt(rows)
    rank = len(rows)
    coordinates = [0] * rank
    best = min(dot(row, row) for row in rows)
    winners = set()

    def visit(i, spent):
        nonlocal best
        if spent > best:
            return
        if i < 0:
            if any(coordinates):
                if spent < best:
                    best = spent
                    winners.clear()
                vector = tuple(sum(z * row[j] for z, row in zip(coordinates, rows))
                               for j in range(len(rows[0])))
                winners.add(vector)
            return
        center = -sum((coordinates[j] * projections[j][i] for j in range(i + 1, rank)), Fraction(0))
        denominator = center.denominator
        squared_radius = (best - spent) * denominator**2 / lengths[i]
        radius = isqrt(squared_radius.numerator // squared_radius.denominator)
        lower = -((radius - center.numerator) // denominator)
        upper = (center.numerator + radius) // denominator
        for value in range(lower, upper + 1):
            coordinates[i] = value
            visit(i - 1, spent + (value - center)**2 * lengths[i])
        coordinates[i] = 0

    visit(rank - 1, Fraction(0))
    return int(best), winners


def verify_lane_grade_reconstruction(chart, scaled_word):
    """Recover the physical Hermitian matrix from the three integer lane grades."""
    prime = chart.cofactor
    root = pow(chart.site, -1, prime)
    row = chart.smaller_row()
    lanes = [scaled_word[i : i + 4] for i in range(0, 12, 4)]
    assert all(dot(lane, lane) % prime == 0 for lane in lanes)
    grades = [dot(lane, lane) // prime for lane in lanes]
    half = pow(2, -1, prime)
    for i, left in enumerate(lanes):
        for j, right in enumerate(lanes):
            ratio = row[i] * pow(row[j], -1, prime) % prime
            inverse = pow(ratio, -1, prime)
            reconstructed = []
            for index in range(4):
                residue = half * (
                    grades[j] * ratio * pow(root, index, prime)
                    + grades[i] * inverse * pow(root, -index, prime)
                ) % prime
                reconstructed.append((residue + prime // 2) % prime - prime // 2)
            conjugate = [right[0], -right[3], -right[2], -right[1]]
            assert [prime * value for value in reconstructed] == ring_product(left, conjugate)


def recover_lane_relation(chart, i, j, grade_ratio):
    """Use the local ratio opposite the denominator prime, with a measured LLL gate."""
    prime = chart.cofactor
    row = chart.smaller_row()
    root = pow(chart.site, -1, prime)
    lifted_root = (root - (root**4 + 1) * pow(4 * root**3, -1, prime)) % prime**2
    assert (lifted_root**4 + 1) % prime**2 == 0
    opposite_ratio = grade_ratio * row[j] * pow(row[i], -1, prime) % prime
    generator = centered_lift(chart, 1)
    first, second = 4 * i, 4 * j
    pair_generator = generator[first : first + 4] + generator[second : second + 4]
    basis = lll_rows(axes(8, prime) + [pair_generator])
    readings = []
    for vector in basis:
        combined = add_multiple(vector[:4], vector[4:], -opposite_ratio)
        numerator = sum(c * lifted_root**l for l, c in enumerate(combined))
        assert numerator % prime == 0
        readings.append(numerator // prime % prime)
    pivot = next(h for h, reading in enumerate(readings) if reading)
    unit = pow(readings[pivot], -1, prime)
    kernel = residue_kernel([unit * reading % prime for reading in readings], pivot, prime)
    rows = lll_rows((fmpz_mat(kernel) * fmpz_mat(basis)).tolist())
    assert abs(int(fmpz_mat(rows).det())) == prime**8
    _, gs_squared, _ = gram_schmidt(rows)
    # The fixture's unscaled squared eligibility cap is strictly below 1/8.
    prefix_length = max(
        (h + 1 for h, gs in enumerate(gs_squared) if 8 * gs <= prime**2), default=0
    )
    if not prefix_length:
        return None
    prefix = rows[:prefix_length]
    assert all(dot(z, z) < prime**2 for z in prefix)
    first = prefix[0]
    assert any(first[4:])
    assert all(ring_product(first[:4], z[4:]) == ring_product(first[4:], z[:4])
               for z in prefix)
    return first[:4], first[4:], prefix_length


def verify_first_shells(public, chart):
    prime = chart.cofactor
    # The scaled smaller dual is generated by qR^3 and one residue lift.
    smaller_basis = lll_rows(axes(12, prime) + [centered_lift(chart, 1)])
    readings = [
        (coefficient * pow(public.root, j, public.prime)) % public.prime
        for coefficient in public.row
        for j in range(4)
    ]
    public_basis = residue_kernel(readings, 8, public.prime)

    def transport(vector):
        numerator = chart.physical_image(vector)
        assert all(x % prime == 0 for x in numerator)
        word = tuple(x // prime for x in numerator)
        assert dot(word, readings) % public.prime == 0
        return word

    assert abs(int(fmpz_mat(smaller_basis).det())) == prime**11
    assert abs(int(fmpz_mat([transport(row) for row in smaller_basis]).det())) == public.prime
    smaller_minimum, smaller_shell = exact_first_shell(smaller_basis)
    physical_minimum, physical_shell = exact_first_shell(public_basis)
    assert {transport(word) for word in smaller_shell} == physical_shell
    assert 4 * smaller_minimum < prime**2
    labels = {word[8] % prime for word in smaller_shell}
    assert 0 not in labels and len(labels) == len(smaller_shell)
    assert {centered_lift(chart, label) for label in labels} == smaller_shell
    for word in smaller_shell:
        verify_lane_grade_reconstruction(chart, word)
    sample = next(iter(smaller_shell))
    grades = [dot(sample[i : i + 4], sample[i : i + 4]) // prime for i in (0, 4, 8)]
    assert grades == [6726015434, 3906878410, 7098279395]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        ratio = grades[i] * pow(grades[j], -1, prime) % prime
        left, right, prefix_length = recover_lane_relation(chart, i, j, ratio)
        assert prefix_length == 4
        for word in smaller_shell:
            first, second = 4 * i, 4 * j
            assert ring_product(word[first : first + 4], right) == ring_product(
                word[second : second + 4], left
            )
    false_ratio = (grades[0] * pow(grades[1], -1, prime) + 1) % prime
    assert recover_lane_relation(chart, 0, 1, false_ratio) is None
    return Fraction(smaller_minimum, prime**2), physical_minimum, len(labels)


def main():
    public = planted_public_check()
    chart = recover_chart(public)
    smaller_minimum, physical_minimum, number_of_labels = verify_first_shells(public, chart)
    assert chart.cofactor == 1714266900041
    assert chart.smaller_row() == (1714266900019, 484, 1)
    assert pow(chart.site, -1, chart.cofactor) == 1214767763000
    side = 343227090192408960
    assert chart.triangular_update == side
    assert chart.columns == [[1, side, -1], [0, 1, side]]
    assert chart.shear == [[-side, 0, 0, 0], [side**2, 0, 0, 0]]
    assert smaller_minimum == Fraction(17731173239, chart.cofactor)
    assert physical_minimum == 1218490507845137547098410317687681
    assert number_of_labels == 8
    print(f"Recovered {chart.cofactor} at stage {chart.stage} from a "
          f"{public.prime.bit_length()}-bit prime")
    print(f"Smaller row {chart.smaller_row()} at {pow(chart.site, -1, chart.cofactor)}")
    print(f"Squared minima {smaller_minimum} and {physical_minimum}")
    print(f"All {number_of_labels} shortest words match, "
          "with distinct nonzero uniquely lifted labels")


if __name__ == "__main__":
    main()
