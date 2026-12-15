"""Certify a population bound for projected ideal classes on the rank-256 input.

Write A for the rows of the rotated generator and t for the other submitted
word. The classes k*t modulo the rows of A form a group of order M. Their
first r coefficients in this basis run through D/Z^r, where D=Z^r+Z*a/M
and a consists of the first r entries of M*t*A^-1. Each of the m projected
points has M/m preimages in the scalar group. The same multiplicity holds in
every translate of that group in the original quotient.

Put U=(A^-1)[:, :r] and C=B*U^T*U for original squared cap B. Every original
word through B maps into the ellipsoid E with quadratic form C^-1. For each
projected point that passes this test, choose one lift inside E. Its fundamental
cell for D has volume 1/m. In the norm defined by C^-1, the cell has radius
at most R for the value computed below. Cells at distinct chosen lifts have
disjoint interiors and lie in (1+R)E. The fraction of projected points that
pass is at most vol(E)*(1+R)^r. The uniform multiplicity gives this same
bound on the fraction of all original quotient classes that pass.
"""
import argparse
import json
import math
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq, fmpz_mat

from compare_external import input_basis
from principal_progressions import CAP, centered, denominator_vector

GRADES = (601161490, 655135883)
RECEIPT = Path(__file__).with_name("principal-population.json")


def projected_basis(a, order):
    """Construct rows H with H/m a basis of D. Certify their span by index."""
    g = math.gcd(order, *a)
    m = order // g
    p = [x // g for x in a]
    r = len(a)
    j = next((i for i in range(r) if math.gcd(m, p[i]) == 1), None)
    diagonal = fmpz_mat([[m * int(i == k) for k in range(r)] for i in range(r)])
    if j is None:
        full = fmpz_mat(diagonal.tolist() + [p]).hnf().tolist()
        initial = fmpz_mat([v for v in full if any(v)])
    else:
        inverse = pow(p[j], -1, m)
        initial = diagonal
        for k in range(r):
            initial[j, k] = centered(inverse * p[k], m) if k != j else 1

    # Bezout gives an inverse to k -> kp modulo m, even if no individual
    # coordinate is a unit. Membership and the exact determinant suffice.
    column = fmpz_mat([[x] for x in [m, *p]])
    bezout, transform = column.hnf(transform=True)
    assert bezout[0, 0] == 1 and transform * column == bezout
    b = [int(transform[0, i + 1]) for i in range(r)]
    reduced = initial.lll(delta=0.90)
    rows = [[int(x) for x in row] for row in reduced.tolist()]
    for row in rows:
        k = sum(x * y for x, y in zip(row, b)) % m
        assert all((v - k * y) % m == 0 for v, y in zip(row, p))
    assert abs(int(reduced.det())) == m ** (r - 1)
    return m, rows


def fraction_bound(gram, den, cap, l1, m, rows, ambient_order):
    r = len(rows)
    # In the C^-1 norm a Babai cell has squared radius at most one quarter
    # of the sum of the squared Gram-Schmidt lengths. Each is bounded by the
    # corresponding basis-vector length. Since ||A||_2 <= l1, C^-1 <= l1^2/B.
    squared_lengths = sum(sum(x*x for x in row) for row in rows)
    radius = arb(fmpq(squared_lengths * l1*l1, 4 * m*m * cap)).sqrt()
    c = arb_mat([[arb(fmpq(cap * g, den**2)) for g in row] for row in gram])
    det_c = c.det()
    assert det_c > 0
    volume = arb.pi() ** (r // 2) / math.factorial(r // 2) * det_c.sqrt()
    fraction = volume * (1 + radius)**r
    ln2 = arb(2).log()
    saving = -fraction.log() / ln2
    bits = max(0, int(saving.lower().floor().unique_fmpz()))
    assert bits == 0 or fraction < arb(2)**(-bits)
    count_bits = min(ambient_order.bit_length(),
                     int(((fraction * ambient_order).log() / ln2).upper().ceil().unique_fmpz()))
    assert ambient_order < 2**count_bits or fraction * ambient_order < arb(2)**count_bits
    return {
        "strict_fraction_bits": bits,
        "negative_log2_fraction_lower_millionths": int((saving * 10**6).lower().floor().unique_fmpz()),
        "cell_radius_upper_billionths": int((radius * 10**9).upper().ceil().unique_fmpz()),
        "strict_count_power_of_two": count_bits,
    }


def certify(rows, target, ambient_order, cap, dimensions):
    n = len(rows)
    assert dimensions and all(2 <= r <= n and r % 2 == 0 for r in dimensions)
    a = fmpz_mat(rows)
    target_row = fmpz_mat([target])
    order, coeff = denominator_vector(a.transpose().solve(target_row.transpose()))
    assert fmpz_mat([coeff]) * a == order * target_row
    assert math.gcd(order, *coeff) == 1 and ambient_order % order == 0

    rhs = fmpz_mat([[int(i == 0)] for i in range(n)])
    den, col = denominator_vector(a.solve(rhs))
    dual = [col]
    for _ in range(max(dimensions) - 1):
        dual.append([-dual[-1][-1], *dual[-1][:-1]])
    u = fmpz_mat(dual).transpose()
    assert a * u == den * fmpz_mat([[int(i == j) for j in range(len(dual))] for i in range(n)])
    gram = (u.transpose() * u).tolist()
    l1 = sum(map(abs, rows[0]))
    assert all(sum(map(abs, row)) <= l1 for row in rows)
    assert all(sum(map(abs, col)) <= l1 for col in zip(*rows))

    for r in dimensions:
        m, basis = projected_basis(coeff[:r], order)
        info = fraction_bound([v[:r] for v in gram[:r]], den, cap, l1, m, basis, ambient_order)
        yield {"dimension": r, "scalar_index": ambient_order // order,
               "projected_preimages_in_scalar_subgroup": order // m, **info}


def control():
    # For the diagonal basis 101*I, the 101 translates of k*(1,10) are
    # indexed by (y-10*x) mod 101. Check all 10,201 torus points directly.
    test = next(certify([[101, 0], [0, 101]], [1, 10], 101**2, 4, [2]))
    occupied = [0] * 101
    for i in range(101):
        for j in range(101):
            if centered(i, 101)**2 + centered(j, 101)**2 <= 4:
                occupied[(j - 10*i) % 101] += 1
    assert sum(occupied) == 13 and test["scalar_index"] == 101
    assert test["strict_fraction_bits"] > 0
    assert max(occupied) * 2**test["strict_fraction_bits"] < 101
    return {"total": 101**2, "occupied": sum(occupied), "max_occupied_per_translate": max(occupied),
            "strict_fraction_bits": test["strict_fraction_bits"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("instance", type=Path)
    parser.add_argument("words", type=Path, help="directory of authenticated public_words.py outputs")
    parser.add_argument("--base", type=int, choices=GRADES, action="append", default=[])
    parser.add_argument("--dimensions", type=int, nargs="+", default=[8, 16, 32])
    parser.add_argument("--output", type=Path, help="write a new JSON receipt; otherwise check the bundled bounds")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 256
    models = {q: input_basis(args.instance, args.words / f"word-{q}.json") for q in GRADES}
    report = {"squared_cap": CAP, "instance_sha256": models[GRADES[0]][3],
              "coordinates": "The first r coordinates of the rotated-generator basis, starting at zero.",
              "scope": "Fraction of all original quotient labels passing the selected-coordinate ellipsoid test.",
              "scope_of_bits": "A positive value k certifies a fraction strictly smaller than 2^(-k).",
              "control": control(), "results": []}
    for q in args.base or GRADES:
        other = next(t for t in GRADES if t != q)
        rows, _, _, _, _, index = models[q]
        for result in certify(rows, models[other][0][0], index, CAP, args.dimensions):
            r = result["dimension"]
            bits = result["strict_fraction_bits"]
            report["results"].append({"base_squared_norm": q, **result})
            print(f"Generator {q:,}, {r} coordinates: projected fraction < 2^-{bits}.", flush=True)
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    else:
        recorded = json.loads(RECEIPT.read_text())
        assert all(recorded[key] == report[key] for key in ("instance_sha256", "squared_cap", "control"))
        for row in report["results"]:
            matched = next(item for item in recorded["results"] if item["base_squared_norm"] == row["base_squared_norm"]
                           and item["dimension"] == row["dimension"])
            for key in ("scalar_index", "projected_preimages_in_scalar_subgroup"):
                assert row[key] == matched[key]
            # Different valid reduced bases may attain a slightly different radius.
            assert row["strict_fraction_bits"] >= matched["strict_fraction_bits"]
            assert row["strict_count_power_of_two"] <= matched["strict_count_power_of_two"]


if __name__ == "__main__":
    main()
