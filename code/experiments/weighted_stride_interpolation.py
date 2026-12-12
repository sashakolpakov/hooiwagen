"""Recover bounded integers from weighted, possibly erroneous congruence lists.

Run with python3 experiments/weighted_stride_interpolation.py (python-flint).
The replay is a constructed affine quadratic system on an integer interval.
Its moduli and offsets are supplied to the solver. A separate CRT search
verifies all solutions of the fixture after interpolation.
"""

from dataclasses import dataclass
from math import comb, gcd, isqrt, lcm, prod

from flint import fmpz_mat, fmpz_poly


@dataclass(frozen=True)
class Reading:
    modulus: int
    residues: tuple[int, ...]
    multiplicity: int | tuple[int, ...]

    def weighted_residues(self):
        weights = self.multiplicity
        if isinstance(weights, int):
            weights = (weights,) * len(self.residues)
        if len(self.residues) != len(weights) or not weights or min(weights) < 1:
            raise ValueError("supply one positive multiplicity per residue")
        return zip(self.residues, weights)


def coefficient_lattice(readings, degree):
    """Intersect the Hasse-coefficient congruences by exact row HNF."""
    dimension = degree + 1
    basis = [[int(i == j) for j in range(dimension)] for i in range(dimension)]
    conditions = 0
    for reading in readings:
        for residue, multiplicity in reading.weighted_residues():
            for j in range(min(multiplicity, dimension)):
                modulus = reading.modulus ** (multiplicity - j)
                functional = [0] * j + [
                    comb(k, j) * pow(residue, k - j, modulus) % modulus
                    for k in range(j, dimension)
                ]
                values = [sum(a*b for a, b in zip(row, functional)) % modulus
                          for row in basis]
                conditions += 1
                if any(values):
                    augmented = [[value, *row] for value, row in zip(values, basis)]
                    augmented.append([modulus] + [0] * dimension)
                    normal = fmpz_mat(augmented).hnf().tolist()
                    assert all(row[0] == 0 for row in normal[1:])
                    basis = [[int(c) for c in row[1:]] for row in normal[1:]]
    return basis, conditions


def decode(readings, degree, radius, divisor_floor):
    """List all |t|<=radius whose matching readings pay at least divisor_floor.

    A matching reading of modulus q and multiplicity m pays a factor q**m.
    The caller supplies a lower bound on the product paid by wanted integers.
    An unsuccessful shortness test returns None, distinct from an empty list.
    """
    if degree < 0 or radius < 1 or divisor_floor < 1:
        raise ValueError("expected a nonnegative degree and positive radius and divisor")
    combined = 1
    for row in readings:
        if row.modulus < 2 or len(set(row.residues)) != len(row.residues):
            raise ValueError("expected a modulus >= 2 and distinct listed residues")
        if any(residue != residue % row.modulus for residue in row.residues):
            raise ValueError("expected least nonnegative residues")
        if gcd(combined, row.modulus) != 1:
            raise ValueError("the agreement product requires pairwise coprime moduli")
        combined *= row.modulus

    basis, conditions = coefficient_lattice(readings, degree)
    dimension = degree + 1
    scales = [radius**j for j in range(dimension)]
    weighted = fmpz_mat([[int(c) * w for c, w in zip(row, scales)] for row in basis])
    determinant = abs(int(weighted.det()))
    generic_short = (dimension**(2*dimension) * 2**(degree*dimension) * determinant**4
                     < divisor_floor**(4*dimension))
    reduced = weighted.lll(delta=0.99, eta=0.51)
    vector = min(reduced.tolist(), key=lambda row: sum(v*v for v in row))
    coefficients = [int(v) // w for v, w in zip(vector, scales)]
    assert all(v == c*w for c, v, w in zip(coefficients, vector, scales))
    norm_squared = sum(int(v)**2 for v in vector)
    short = dimension * norm_squared < divisor_floor**2
    print(f"degree cap {degree}, {conditions} Hasse conditions, "
          f"weighted determinant {determinant.bit_length()} bits, "
          f"LLL determinant guarantee {generic_short}, measured guarantee {short}")
    if not short:
        return None
    polynomial = fmpz_poly(coefficients)
    assert polynomial
    roots = []
    for factor, _ in polynomial.factor()[1]:
        if factor.degree() != 1:
            continue
        numerator, denominator = -int(factor[0]), int(factor[1])
        if numerator % denominator:
            continue
        root = numerator // denominator
        if abs(root) <= radius:
            assert polynomial(root) == 0
            paid = prod(row.modulus**weight for row in readings
                        for residue, weight in row.weighted_residues()
                        if root % row.modulus == residue)
            if paid >= divisor_floor:
                roots.append(root)
    print(f"interpolant degree {polynomial.degree()}, scored interval roots {len(roots)}")
    return sorted(roots)


@dataclass(frozen=True)
class QuadRow:
    prime: int
    offset: int
    half_shift: int
    cost: int

    def at(self, t):
        # Minimize c*y*(y-delta) over y = t-offset mod prime. Up to
        # the known constant c*delta/4 this is c*(y-delta/2)**2.
        y = (t - self.offset) % self.prime
        return min(self.cost * x * (x-self.half_shift) for x in (y, y-self.prime))

    def options(self, budget):
        span = isqrt(budget // self.cost) + 2
        possible = {}
        for y in range(-span, span+1):
            value = self.cost * y * (y-self.half_shift)
            if value <= budget:
                key = (self.offset + y) % self.prime
                possible[key] = min(value, possible.get(key, value))
        return sorted(possible.items())


def assured_divisor(rows, readings, budget):
    """Exact product knapsack upper bound on the loss from missed readings."""
    worst = [1] * (budget+1)
    for row, reading in zip(rows, readings):
        missed_cost = row.cost * (1 + row.half_shift)
        lost_factor = row.prime ** reading.multiplicity
        for cap in range(budget, missed_cost-1, -1):
            worst[cap] = max(worst[cap], lost_factor * worst[cap-missed_cost])
    return prod(row.modulus**row.multiplicity for row in readings) // worst[budget]


def minimum_scored_product(rows, readings, budget):
    """Bound the paid modulus even when several cost levels have different weights."""
    best = {0: 1}
    for row, reading in zip(rows, readings):
        multiplicities = dict(reading.weighted_residues())
        next_best = {}
        for residue, increment in row.options(budget):
            local = row.prime**multiplicities.get(residue, 0)
            for prior_cost, prior_product in best.items():
                cost = prior_cost + increment
                if cost <= budget:
                    product = prior_product * local
                    if cost not in next_best or product < next_best[cost]:
                        next_best[cost] = product
        best = next_best
    return min(best.values())


def independent_crt(rows, budget, radius):
    """Branch on original physical row energies until CRT fixes the integer."""
    visited = 0
    dilute = []
    for row in rows:
        dilute.append(row.options(budget))
    found = []

    def descend(i, residue, modulus, cost):
        nonlocal visited
        visited += 1
        if modulus > 2*radius:
            candidate = residue if residue <= radius else residue-modulus
            if abs(candidate) <= radius and sum(row.at(candidate) for row in rows) <= budget:
                found.append(candidate)
            return
        if i == len(rows):
            raise ValueError("reference requires full period larger than the interval")
        row = rows[i]
        inverse = pow(modulus, -1, row.prime)
        for option, increment in dilute[i]:
            if cost + increment <= budget:
                lift = (option - residue) * inverse % row.prime
                descend(i+1, residue + modulus*lift, modulus*row.prime, cost+increment)

    descend(0, 0, 1, 0)
    return sorted(found), visited


def soft_replay():
    """Price both exact matches and one-unit misses using a second affine fixture."""
    moduli = [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,
              1063,1069,1087,1091,1093,1097,1103,1109,1117,1123]
    radius, budget = 10**27, 7
    interior = 271828182845904523536028747
    errors = {1:-1, 4:1, 8:-1, 11:1, 12:1, 15:-1, 18:1}
    rows = [QuadRow(q, (interior-errors.get(i, 0)) % q, 0, 1)
            for i, q in enumerate(moduli)]
    # Under only a 13-of-20 exact-match promise, average the payoff over
    # all possible 13 sites, then apply weighted Cauchy-Schwarz. Every
    # choice of nonnegative row weights has worst-subset Johnson scale at
    # most prod(moduli)**((13/20)**2), strictly less than the target radius.
    assert prod(moduli)**169 < radius**400
    readings = [
        Reading(row.prime, ((row.offset-1)%row.prime, row.offset, (row.offset+1)%row.prime),
                (3, 12, 3)) for row in rows
    ]
    floor = minimum_scored_product(rows, readings, budget)
    roots = decode(readings, 19, radius, floor)
    assert roots is not None
    valid = [t for t in roots if sum(row.at(t) for row in rows) <= budget]
    expected, nodes = independent_crt(rows, budget, radius)
    assert valid == expected == [interior]
    print(f"multi-level original energy {sum(row.at(interior) for row in rows)}, "
          f"certified solution {valid[0]}, independent CRT nodes {nodes}")


def main():
    moduli = [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091]
    radius, budget = 10**22, 4
    # Fixture construction alone uses the known interior point. Its soft
    # prefix constraints have two real ties at selected rows and three errors.
    interior = 3141592653589793238462
    displacements = {1: 1, 4: -1, 5: 1, 10: 1}
    rows = [QuadRow(q, (interior-displacements.get(i, 0)) % q, int(i in (2,5)),
                    1 if i < 7 else 2) for i, q in enumerate(moduli)]
    readings = [Reading(row.prime, tuple(a for a, _ in row.options(0)), 4 * row.cost)
                for row in rows]
    # Compute the prospective single-list scale exactly for ALL labels per
    # row at the full cap. Its geometric mean lies far below the window.
    sizes = [len(row.options(budget)) for row in rows]
    common = lcm(*sizes)
    full_scale_power = prod(row.prime ** (common//s) for row, s in zip(rows, sizes))
    assert full_scale_power * (10**10)**common < radius**common
    flat = [Reading(row.prime, tuple(a for a, _ in row.options(budget)), 1)
            for row in rows]
    print("Full-cap lists at unit multiplicity")
    assert decode(flat, 9, radius, prod(moduli)) is None
    print("Energy-priced narrow lists")
    floor = assured_divisor(rows, readings, budget)
    roots = decode(readings, 9, radius, floor)
    assert roots is not None
    valid = [t for t in roots if sum(row.at(t) for row in rows) <= budget]
    expected, nodes = independent_crt(rows, budget, radius)
    assert expected == valid == [interior]
    winner = valid[0]
    errors = [i for i, row in enumerate(readings) if winner % row.modulus not in row.residues]
    print(f"full-cap list sizes {sizes}, radius/full-list scale > 10^10")
    print(f"original energy {sum(row.at(winner) for row in rows)}, "
          f"missed row indices {errors}, certified solution {winner}")
    print(f"independent energy/CRT audit visited {nodes} nodes and confirmed the complete list")
    print("Separate threshold experiment with graded multiplicities (3,12,3)")
    soft_replay()


if __name__ == "__main__":
    main()
