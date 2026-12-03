"""Recover a native signing and a centered scale from supplied magnitudes.

Run python3 experiments/supported_sign_scale.py for four audited profiles.
The small magnitude profiles come from native minimum words.
The 24-site profile was selected by testing norms of coefficient-dominant
trial words for primality. Its modulus lies outside the native test interval.
None of the profiles supplies signs or a multiplier to the selector.
Requires python-flint.
"""
import argparse
from fractions import Fraction
from itertools import product
import json
from math import gcd, prod

from flint import fmpz, fmpz_mat, fmpz_poly


LARGE_PRIME = int(
    "7332618963193731450166213832875269233938738533468693944630432931"
    "705569028423702185082988156245942549907320354791582739330814721"
)
LARGE_ROOT = int(
    "475306890054978298405955723345774173748318848845136112270954"
    "5302187257736155204274055388361092889482242450210059303412255314493"
)
LARGE_SITES = (2, 3, 4, 8, 10, 12, 14, 15, 19, 21, 22, 28,
               31, 33, 37, 38, 39, 41, 45, 49, 52, 56, 58, 61)
DEFAULT_CARRY_BUDGET = 1024


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def nearest_plane(rows, target):
    """Return a lattice word close to the target using exact Gram--Schmidt."""
    orthogonal = []
    for row in rows:
        residual = list(row)
        for normal in orthogonal:
            factor = Fraction(dot(row, normal), dot(normal, normal))
            residual = [x - factor * y for x, y in zip(residual, normal)]
        orthogonal.append(residual)

    remainder = list(target)
    lattice_word = [0] * len(target)
    for row, normal in zip(reversed(rows), reversed(orthogonal)):
        coefficient = round(Fraction(dot(remainder, normal), dot(normal, normal)))
        for i, value in enumerate(row):
            lattice_word[i] += coefficient * value
            remainder[i] -= coefficient * value
    return lattice_word


def parity_carries(row, prime):
    """Orient the first sign positively. Other signs are independently +/-1."""
    radius = sum(abs(value) for value in row[1:])
    low = -((radius - row[0]) // prime)
    high = (row[0] + radius) // prime
    first = low + ((sum(row) - low) % 2)
    return range(first, high + 1, 2)


def price_carries(rows, prime, residues, budget):
    """Find a signing using a basis minimizing the product of carry list sizes."""
    s = len(residues)
    # Coordinate rows give one fixed sign and two choices per remaining site.
    candidates = rows + [[prime * (i == j) for i in range(s)] for j in range(s)]
    ordered = [(parity_carries(row, prime), row) for row in candidates]
    ordered.sort(key=lambda pair: len(pair[0]))
    if not ordered[0][0]:
        return None, dict(carry_counts=[], carry_product=0, carry_tuples_tested=0)

    selected = []
    lists = []
    for choices, row in ordered:
        if fmpz_mat(selected + [row]).rank() == len(selected):
            continue
        selected.append(row)
        lists.append(choices)
        if len(selected) == s:
            break
    assert len(selected) == s
    counts = [len(choices) for choices in lists]
    work = dict(carry_counts=counts, carry_product=prod(counts), carry_tuples_tested=0)
    numerator, denominator = fmpz_mat(selected).inv().numer_denom()
    for carries in product(*lists):
        if work["carry_tuples_tested"] == budget:
            break
        work["carry_tuples_tested"] += 1
        column = fmpz_mat([[prime * k] for k in carries])
        scaled = [int(entry[0]) for entry in (numerator * column).tolist()]
        if any(abs(value) != denominator for value in scaled):
            continue
        signs = [int(value // denominator) for value in scaled]
        if signs[0] == 1 and dot(signs, residues) % prime == 0:
            return signs, work
    return None, work


def zero_height_rows(reduced, signs, prime):
    """A saturated basis of the scale-lattice slice z·signs=0."""
    heights = [dot(row, signs) for row in reduced.tolist()]
    assert all(height % prime == 0 for height in heights)
    column = fmpz_mat([[height // prime] for height in heights])
    hnf, change = column.hnf(transform=True)
    assert change * column == hnf and abs(change.det()) == 1
    # p e_i is in the scale lattice and has normalized height +/-1.
    assert [int(row[0]) for row in hnf.tolist()] == [1] + [0] * (len(signs) - 1)
    kernel = fmpz_mat(change.tolist()[1:]) * reduced
    return [list(map(int, row)) for row in kernel.lll(gram="exact").tolist()]


def recover(n, prime, root, profile, max_carry_tuples=DEFAULT_CARRY_BUDGET):
    """Accept only the native triple and a sequence of (site, magnitude)."""
    if n < 2 or n & (n - 1) or prime <= 2 or not fmpz(prime).is_prime():
        raise ValueError("expected a dyadic degree and an odd prime")
    if pow(root, n, prime) != prime - 1:
        raise ValueError("root has the wrong multiplicative order")
    sites = [index for index, _ in profile]
    if not sites or len(set(sites)) != len(sites) or any(i < 0 or i >= n for i in sites):
        raise ValueError("expected distinct support positions in range and a nonempty profile")
    if max_carry_tuples < 0:
        raise ValueError("expected a nonnegative carry budget")
    if any(magnitude <= 0 or magnitude % prime == 0 for _, magnitude in profile):
        raise ValueError("expected positive magnitudes nonzero modulo the prime")

    residues = [magnitude * pow(root, index, prime) % prime for index, magnitude in profile]
    s = len(sites)
    inverse_first = pow(residues[0], -1, prime)
    basis = [[value * inverse_first % prime for value in residues]]
    for j in range(1, s):
        basis.append([prime * (i == j) for i in range(s)])

    # Every row z is a scalar multiple of residues mod p. If a signing is
    # native then z·signs is divisible by p; for these rows it must be zero.
    matrix = fmpz_mat(basis)
    reduced, change = matrix.lll(gram="exact", transform=True)
    assert change * matrix == reduced and abs(change.det()) == 1
    rows = [list(map(int, row)) for row in reduced.tolist()]
    short = [row for row in rows if sum(map(abs, row)) < prime]
    result = dict(degree=n, prime_bits=prime.bit_length(), support=s, short_rank=len(short))
    if len(short) == s:
        return dict(result, status="no native signing")
    if len(short) == s - 1:
        kernel, dimension = fmpz_mat(short).nullspace()
        assert dimension == 1
        signs = [int(row[0]) for row in kernel.tolist()]
        divisor = gcd(*signs)
        signs = [value // divisor for value in signs]
        if any(abs(value) != 1 for value in signs) or dot(signs, residues) % prime:
            return dict(result, status="no native signing")
        rounding_basis = short
    else:
        signs, work = price_carries(rows, prime, residues, max_carry_tuples)
        result.update(work)
        if signs is None:
            exhausted = work["carry_tuples_tested"] < work["carry_product"]
            return dict(result, status="carry budget exhausted" if exhausted else "no native signing")
        rounding_basis = zero_height_rows(reduced, signs, prime)
    digits = [(site, sign * magnitude) for (site, magnitude), sign in zip(profile, signs)]
    result.update(word=digits, energy=sum(value * value for _, value in digits))

    # The seed is in the scale lattice and has signed height p. Its
    # translates by short rows preserve that height, even before centering.
    seed = [prime * signs[0]] + [0] * (s - 1)
    target = [Fraction(prime * sign, s) for sign in signs]
    shift = nearest_plane(rounding_basis, [x - y for x, y in zip(target, seed)])
    lifted = [a + b for a, b in zip(shift, seed)]
    assert dot(signs, lifted) == prime
    scale = lifted[0] * inverse_first % prime
    centered = [(scale * b + prime // 2) % prime - prime // 2 for b in residues]
    if centered != lifted or any(sign * z <= 0 for sign, z in zip(signs, centered)):
        return dict(result, status="signing recovered; rounding missed the scale")
    assert scale and sum(map(abs, centered)) == prime
    assert sum(value * pow(root, site, prime) for site, value in digits) % prime == 0
    return dict(result, status="signing and scale recovered", scale=scale, normalized_l1=1)


def audit_minimum(n, prime, root, result, coefficient_dominant=False):
    """Check optimality after acquisition, separately from sign recovery."""
    if coefficient_dominant:
        word = [0] * n
        for index, value in result["word"]:
            word[index] = value
        absolute_norm = int(fmpz_poly([1] + [0] * (n - 1) + [1]).resultant(fmpz_poly(word)))
        # A native word of absolute norm p generates the index-p ideal.
        # Every other word is f*h. A non-monomial integral h (or a monomial
        # of magnitude >=2) has coefficient energy >=2. Parseval and the
        # reverse triangle inequality then give a strict energy gap.
        lower = 2 * max(map(abs, word)) - sum(map(abs, word))
        assert absolute_norm == prime and lower > 0 and 2 * lower**2 > result["energy"]
        assert all((site + n // 2) % n not in dict(result["word"]) for site, _ in result["word"])
        return dict(method="prime norm and embedding lower bound",
                    embedding_magnitude_lower_bound=lower, minimum=result["energy"])

    if __package__:
        from .native_target_selection import select_orbit
    else:
        from native_target_selection import select_orbit
    reference = select_orbit(n, prime, root)
    assert reference.optimum == result["energy"]
    return dict(method="independent native orbit join", minimum=reference.optimum,
                build_words=reference.build_count, query_words=reference.query_count)


def fixtures(max_carry_tuples=DEFAULT_CARRY_BUDGET):
    cases = [
        (64, 67073, 1266, [(i, 1) for i in (0, 18, 41, 44)], False),
        (128, 4294968833, 3579871529, [(i, 1) for i in (0, 1, 65, 78, 110, 114)], False),
        (64, LARGE_PRIME, LARGE_ROOT, [(i, 96 if j == 0 else 1)
                                      for j, i in enumerate(LARGE_SITES)], True),
        (8, 881, 767, [(i, 1) for i in (0, 1, 2, 3, 4, 6, 7)], False),
    ]
    results = []
    for n, prime, root, profile, dominant in cases:
        result = recover(n, prime, root, profile, max_carry_tuples)
        if result["status"] != "carry budget exhausted":
            assert result["status"] == "signing and scale recovered"
            result["independent_audit"] = audit_minimum(n, prime, root, result, dominant)
            if prime == 881:
                assert result["short_rank"] < result["support"] - 1
                assert result["carry_tuples_tested"] == result["carry_product"] == 1
        results.append(result)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs=3, type=int, metavar=("N", "P", "ROOT"))
    parser.add_argument("--digits", nargs="+", metavar="SITE=MAGNITUDE")
    parser.add_argument("--max-carry-tuples", type=int, default=DEFAULT_CARRY_BUDGET,
                        help="maximum candidate right-hand sides to test for an incomplete short-row rank")
    args = parser.parse_args()
    if args.max_carry_tuples < 0:
        parser.error("expected a nonnegative carry budget")
    if bool(args.native) != bool(args.digits):
        parser.error("supply --native and --digits together")
    if args.native:
        try:
            profile = [tuple(map(int, digit.split("="))) for digit in args.digits]
            result = recover(*args.native, profile, args.max_carry_tuples)
        except ValueError as exc:
            parser.error(str(exc))
    else:
        result = fixtures(args.max_carry_tuples)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
