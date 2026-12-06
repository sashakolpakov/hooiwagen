"""Recover pairwise Boolean signs in an exact rational kernel.

Run without arguments for the published degree-32 minimum profile. The input
specifies its magnitudes, never its signs. The default replay also runs an
independent native minimum search. Requires python-flint.
"""

import argparse
import json
from fractions import Fraction
from itertools import combinations

from flint import fmpq, fmpq_mat

if __package__:
    from .native_target_selection import _parameters, select_orbit
else:
    from native_target_selection import _parameters, select_orbit


def kernel_rows(rows, size):
    """Return the coordinate forms of a rational basis of the kernel."""
    if any(len(row) != size for row in rows):
        raise ValueError("each equation must have one entry per sign")
    matrix = fmpq_mat([
        [fmpq(x.numerator, x.denominator) if isinstance(x, Fraction) else x for x in row]
        for row in rows
    ]) if rows else fmpq_mat(0, size)
    echelon, rank = matrix.rref()
    pivots = [next(j for j in range(size) if echelon[i, j]) for i in range(rank)]
    free = [j for j in range(size) if j not in pivots]
    basis = [[int(i == j) for j in free] for i in range(size)]
    for i, pivot in enumerate(pivots):
        basis[pivot] = [-echelon[i, j] for j in free]
    return basis


def product_form(left, right):
    """Coefficients of left^T T right in the upper triangle of symmetric T."""
    return [
        left[i] * right[j] if i == j else left[i] * right[j] + left[j] * right[i]
        for i in range(len(left)) for j in range(i, len(left))
    ]


def constant_value(target, equations):
    """Evaluate a linear form if it is constant on an affine solution set."""
    residual = list(target)
    value = 0
    for pivot, row in equations:
        coefficient = residual[pivot]
        if coefficient:
            value += coefficient * row[-1]
            for j in range(pivot, len(residual)):
                residual[j] -= coefficient * row[j]
    return None if any(residual) else value


def close_sign_products(rows, size):
    """Return forced products of coordinates of Boolean words in ker(rows).

    Every pair with a constant product on the affine symmetric-matrix
    relaxation is checked each round. Each new signed equality is imposed on
    the next kernel. An unresolved result may still have no Boolean word.
    """
    if size < 1:
        raise ValueError("expected at least one sign")
    rows = list(rows)
    rounds = []
    forced = {}
    while True:
        basis = kernel_rows(rows, size)
        dimension = len(basis[0])
        if not dimension:
            return dict(status="infeasible", reason="zero kernel", rounds=rounds)
        diagonal = [product_form(coord, coord) + [1] for coord in basis]
        columns = len(diagonal[0]) - 1
        echelon, rank = fmpq_mat(diagonal).rref()
        equations = []
        for row in echelon.tolist()[:rank]:
            pivot = next(j for j, entry in enumerate(row) if entry)
            if pivot == columns:
                return dict(status="infeasible", reason="inconsistent squares", rounds=rounds)
            equations.append((pivot, row))

        merges = []
        implied = 0
        for i, j in combinations(range(size), 2):
            value = constant_value(product_form(basis[i], basis[j]), equations)
            if value is None:
                continue
            if value not in (-1, 1):
                return dict(status="infeasible", reason="non-Boolean product",
                            pair=[i, j], value=str(value), rounds=rounds)
            sign = int(value)
            forced[i, j] = sign
            if all(a == sign * b for a, b in zip(basis[i], basis[j])):
                implied += 1
            else:
                equation = [0] * size
                equation[i], equation[j] = 1, -sign
                merges.append(equation)
        rounds.append(dict(kernel_dimension=dimension, symmetric_variables=columns,
                           square_rank=rank, linear_pairs=implied, new_pairs=len(merges)))
        if merges:
            rows.extend(merges)
            continue
        pairs = [[i, j, value] for (i, j), value in sorted(forced.items())]
        if dimension == 1:
            signs = [1] + [forced[0, i] for i in range(1, size)]
            return dict(status="resolved up to sign", signs=signs, pairs=pairs, rounds=rounds)
        return dict(status="unresolved", pairs=pairs, rounds=rounds)


def recover(n, prime, root, profile):
    """Generate homogeneous equations from all scales 1 through bitlen(p)."""
    n, prime, root = _parameters(n, prime, root)
    sites = [i for i, _ in profile]
    if (not sites or len(set(sites)) != len(sites) or
            any(i < 0 or i >= n or d <= 0 for i, d in profile)):
        raise ValueError("expected distinct sites in range with positive magnitudes")
    residues = [d * pow(root, i, prime) % prime for i, d in profile]
    rows = []
    for scale in range(1, prime.bit_length() + 1):
        row = [(scale * x + prime // 2) % prime - prime // 2 for x in residues]
        bound = sum(map(abs, row))
        # The signed sum is a multiple of p and has the parity of sum(row).
        if bound < prime or (bound < 2 * prime and sum(row) % 2 == 0):
            rows.append(row)
    result = close_sign_products(rows, len(sites))
    result.update(degree=n, prime=prime, root=root, profile=profile,
                  scales_tried=prime.bit_length(), homogeneous_rows=len(rows))
    if result["status"] == "resolved up to sign":
        signs = result["signs"]
        if sum(x * sign for x, sign in zip(residues, signs)) % prime:
            result.update(status="no native signing", reason="resolved pair fails congruence")
        else:
            result["word"] = [(i, sign * d) for (i, d), sign in zip(profile, signs)]
            result["energy"] = sum(d * d for _, d in profile)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs=3, type=int, metavar=("N", "P", "ROOT"))
    parser.add_argument("--digits", nargs="+", metavar="SITE=MAGNITUDE")
    parser.add_argument("--audit-minimum", action="store_true",
                        help="run a separate exhaustive native minimum search")
    args = parser.parse_args()
    if bool(args.native) != bool(args.digits):
        parser.error("supply --native and --digits together")
    if args.native:
        native = args.native
        try:
            profile = [tuple(map(int, item.split("="))) for item in args.digits]
            result = recover(*native, profile)
        except ValueError as exc:
            parser.error(str(exc))
    else:
        native = (32, 40420481, 29568286)
        # Rotate the published degree-32 minimum's magnitudes by one place.
        # This rotation was selected by comparing linear and quadratic ranks.
        profile = [(i, 1) for i in (1, 2, 7, 14, 18, 19, 25, 30)]
        result = recover(*native, profile)
        assert result.get("energy") == 8 and result["rounds"][0]["new_pairs"] == 26
    if not args.native or args.audit_minimum:
        reference = select_orbit(*native)
        result["independent_minimum"] = reference.optimum
        if not args.native:
            assert result["energy"] == reference.optimum
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
