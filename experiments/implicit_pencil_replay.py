"""Eliminate hidden parameters and check roots in a native cyclotomic lattice.

Requires PARI/GP and python-flint. The row indices and parameter box are fixture
choices. An independent exact search certifies the returned minimum.
"""

from ast import literal_eval
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod
import json
import subprocess

from flint import fmpz_mat

from folded_anchor_windows import energy, evaluate, first_in_ball, native_basis, native_span, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_torus_arithmetic import ball



def lift_native_root(root, p, h, n):
    """Lift a simple root of X**n+1, doubling the precision at each step."""
    precision = 1
    while precision < h:
        precision = min(2 * precision, h)
        modulus = p**precision
        derivative = n * pow(root, n-1, modulus)
        root = (root - (pow(root, n, modulus) + 1) * pow(derivative, -1, modulus)) % modulus
    assert pow(root, n, p**h) == p**h-1
    return root


def field_roots(n, left, right, parameters):
    commands = [
        f"field=z^{n}+1;",
        "nf=nfinit(field);",
        f"a=Mod(Polrev({left},z),field);",
        f"b=Mod(Polrev({right},z),field);",
        "pencil=(x-a)^2-t*b^2;",
    ]
    for i, coeffs in enumerate(parameters):
        commands.extend([
            f"p=Polrev({list(coeffs)},t);",
            "r=polresultant(p,pencil,t);",
            'if(poldegree(r,x)!=2*poldegree(p,t),error("lost leading coefficient"));',
            "roots=nfroots(nf,r);",
            f"for(j=1,#roots,v=vector({n},k,polcoef(lift(roots[j]),k-1));"
            f"if(denominator(v)==1,print([{i},v])));",
        ])
    commands.append('print("done");')
    run = subprocess.run(["gp", "-fq"], input="\n".join(commands), text=True,
                         capture_output=True, check=True)
    lines = run.stdout.splitlines()
    if run.stderr or not lines or lines[-1] != "done":
        raise RuntimeError(run.stderr or "incomplete GP output")
    result = []
    for line in lines[:-1]:
        i, word = literal_eval(line)
        result.append((parameters[i], tuple(word)))
    return result


def local_parameters(word, left, right, n, p, omega):
    fibers = {}
    for j in range(1, 2 * n, 2):
        rho = pow(omega, j, p)
        denominator = evaluate(right, rho, p)
        if denominator:
            ratio = ((evaluate(word, rho, p) - evaluate(left, rho, p))
                     * pow(denominator, -1, p)) % p
            fibers.setdefault(ratio * ratio % p, Counter())[ratio] += 1
    return fibers



def affine_candidates(left, right, p, omega, cap):
    """Intersect a+b Q(zeta_8) with the native lattice and search its exact ellipsoid."""
    n = len(left)
    basis = native_span([right, list(rotate(right, n//4))], p, omega)
    assert len(basis) == 4 and evaluate(left, omega, p) == 0
    matrix = fmpz_mat(basis)
    gram = matrix * matrix.transpose()
    inverse = gram.inv()
    pairing = fmpz_mat([left]) * matrix.transpose()
    offset = -pairing * inverse
    projected_energy = (offset * gram * offset.transpose())[0, 0]

    def rational(x):
        return Fraction(int(x.p), int(x.q))

    perpendicular_energy = energy(left) - rational(projected_energy)
    remaining = cap - perpendicular_energy
    assert remaining >= 0
    intervals = []
    for j in range(4):
        # |c_j - offset_j|² <= remaining * (Gram^{-1})_jj.
        center = rational(offset[0, j])
        scaled_radius = remaining * rational(inverse[j, j]) * center.denominator**2
        radius = isqrt(scaled_radius.numerator // scaled_radius.denominator)
        lo = -((radius - center.numerator) // center.denominator)
        hi = (center.numerator + radius) // center.denominator
        intervals.append((lo, hi))
    hits = []
    for coeffs in product(*(range(lo, hi+1) for lo, hi in intervals)):
        word = tuple(x + sum(c*v for c, v in zip(coeffs, col))
                     for x, col in zip(left, zip(*basis)))
        assert evaluate(word, omega, p) == 0
        if 0 < energy(word) <= cap:
            hits.append((energy(word), word, coeffs))
    return sorted(hits), {
        "rank": len(basis), "gram": [[int(x) for x in row] for row in gram.tolist()],
        "perpendicular_energy": str(perpendicular_energy), "coordinate_intervals": intervals,
        "coefficient_tuples": prod(max(0, hi-lo+1) for lo, hi in intervals),
        "accepted_words": len(hits),
    }


def high_precision_fibers(word, left, right, p, omega, bound):
    """Audit z=((word-left)/right)^2 only after the affine search."""
    n = len(word)
    height_cap = (1 + 2*(bound + energy(left))) * (1 + energy(right))
    threshold = (2 * height_cap**2)**n
    h, modulus = 1, p
    while modulus <= threshold:
        h += 1
        modulus *= p
    assert modulus // p <= threshold < modulus
    report = []
    for fiber in (1, 3):
        exponents = list(range(fiber, 2*n, 4))
        readings = []
        for j in exponents:
            r = pow(omega, j, p)
            lift = lift_native_root(r, p, h, n)
            assert lift % p == r and pow(lift, n, modulus) == modulus-1
            numerator = (evaluate(word, lift, modulus) - evaluate(left, lift, modulus)) % modulus
            denominator = evaluate(right, lift, modulus)
            if numerator % p and denominator % p:
                quotient = numerator * pow(denominator, -1, modulus) % modulus
                readings.append(quotient**2 % modulus)
        full_constant = len(readings) == len(exponents) and len(set(readings)) == 1
        report.append(dict(exponents_mod_four=fiber, sites=len(exponents),
                           unit_sites=len(readings), distinct_unit_values=len(set(readings)),
                           constant_on_full_unit_fiber=full_constant,
                           full_fiber_value=readings[0] if full_constant else None))
    assert any(row["constant_on_full_unit_fiber"] for row in report)
    return dict(height_cap=height_cap, exponent=h, modulus=modulus,
                threshold=threshold, fibers=report)


def affine_comparison(n, p, omega, left, right, cap):
    hits, report = affine_candidates(left, right, p, omega, cap)
    assert hits
    best_energy, best_word, coeffs = hits[0]
    # Independent enumeration of the physical ball, including all tied minima.
    counts = Counter()
    all_hits = set()
    ball_visits = 0
    for word, cost in ball(n, cap):
        ball_visits += 1
        if cost and evaluate(word, omega, p) == 0:
            counts[cost] += 1
            all_hits.add(word)
    assert best_energy == min(counts) == cap == 4 and best_word in all_hits
    return dict(**report, search_cap=cap, selected_coefficients=coeffs,
                selected_word=best_word, energy=best_energy,
                independent_ball_visits=ball_visits, native_counts=dict(counts),
                post_selection_precision=high_precision_fibers(best_word, left, right, p, omega, cap))

def main():
    n, p, omega = 16, 577, 400
    rows = reduce_rows(native_basis(n, p, omega), .75)
    left, right = rows[13], rows[5]
    cap = min(energy(left), energy(right)) - 1
    parameters = [coeffs + (1,) for degree in (1, 2)
                  for coeffs in product((-1, 0, 1), repeat=degree)]
    candidates = field_roots(n, left, right, parameters)
    accepted = {(poly, word) for poly, word in candidates
                if 0 < energy(word) <= cap and evaluate(word, omega, p) == 0}
    quadratic = sorted(word for poly, word in accepted if poly == (1, 0, 1))
    assert quadratic
    word = quadratic[0]
    smaller, nodes = first_in_ball(rows, energy(word) - 1)
    assert smaller is None and energy(word) == 4
    fibers = local_parameters(word, left, right, n, p, omega)
    assert len(fibers) == 2 and all((t*t+1) % p == 0 and len(v) == 2
                                    for t, v in fibers.items())
    print(json.dumps({
        "input": [n, p, omega],
        "guide_energies": [energy(left), energy(right)],
        "least_input_lll_row_energy": min(map(energy, rows)),
        "parameter_polynomials_tested": len(parameters),
        "integral_root_occurrences": len(candidates),
        "accepted_words": len({v for _, v in accepted}),
        "verified_witness": word,
        "witness_energy": energy(word),
        "nonzero_denominator_branches_by_parameter": fibers,
        "exhaustive_nodes_through_strict_lower_cap": nodes,
        "affine_comparison": affine_comparison(n, p, omega, left, right, cap),
    }, indent=2))


if __name__ == "__main__":
    main()
