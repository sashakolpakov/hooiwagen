"""Test a rank-four native Gaussian dual with a plane of shortest directions.

Run with python3 -B and python-flint. Coordinates are scaled by the prime.
"""

from fractions import Fraction
from itertools import combinations

from flint import fmpz, fmpz_mat

from check_smaller_prime_metric_recovery import (
    axes, exact_first_shell, gram_schmidt, lll_rows, residue_kernel,
)


def recover_plane(prime, root, coefficients):
    slope = coefficients[1]
    inverse = pow(1 + slope*slope, -1, prime)
    u = (coefficients[2] + slope*coefficients[3]) * inverse % prime
    v = (slope*coefficients[2] - coefficients[3]) * inverse % prime
    native_row = [value * pow(root, j, prime) % prime for value in coefficients for j in (0, 1)]
    native = lll_rows(axes(8, prime) + [native_row])
    incumbent = min(sum(x*x for x in row) for row in native)
    assert 1024*incumbent < prime**2
    opposite = (root - (root*root+1)*pow(2*root, -1, prime)) % (prime*prime)
    assert (opposite*opposite + 1) % (prime*prime) == 0
    constrained = native
    for equation in ((-u,-v,1,0), (v,-u,0,1)):
        values = []
        for row in constrained:
            total = sum(weight * (row[2*i] + opposite*row[2*i+1])
                        for i, weight in enumerate(equation))
            value, rem = divmod(total, prime)
            assert rem == 0
            values.append(value % prime)
        pivot = next(i for i, value in enumerate(values) if value)
        pivot_inverse = pow(values[pivot], -1, prime)
        kernel = residue_kernel([value * pivot_inverse % prime for value in values], pivot, prime)
        constrained = lll_rows((fmpz_mat(kernel) * fmpz_mat(constrained)).tolist())
    _, levels, _ = gram_schmidt(constrained)
    stop = max((i+1 for i, value in enumerate(levels) if 1024*value <= prime**2), default=0)
    return native, constrained[:stop]


def main():
    offset = next(m for m in range(1024, 2000, 2) if fmpz(m**4+1).is_prime())
    prime = offset**4 + 1
    slope = pow(offset, -1, prime)
    root = slope*slope % prime
    coefficients = (1, slope, (5+2*slope)*pow(4,-1,prime) % prime,
                    (-2+5*slope)*pow(4,-1,prime) % prime)
    native, prefix = recover_plane(prime, root, coefficients)
    assert fmpz_mat(prefix).rank() == len(prefix) == 4

    def on_graph(word):
        return all(4*word[4+j] == 5*word[j]+2*word[2+j]
                   and 4*word[6+j] == -2*word[j]+5*word[2+j] for j in (0, 1))

    assert all(on_graph(word) for word in prefix)
    # The reference solver sees only the original native lattice.
    grade, shell = exact_first_shell(native)
    assert grade == 45*(offset**6+offset**4+offset**2+1)
    assert len(shell) == 8 and all(on_graph(word) for word in shell)
    assert fmpz_mat(list(shell)).rank() == 4
    for pair in combinations(range(4), 2):
        projected = [[word[2*i+j] for i in pair for j in (0, 1)] for word in shell]
        assert fmpz_mat(projected).rank() == 4
    print(f"Offset {offset}, prime {prime}, native row {coefficients}")
    print(f"Squared minimum {Fraction(grade,prime**2)}, all eight words recovered in the plane")
    print("All six lane-pair projections of the shortest shell span ordinary rank four")


if __name__ == "__main__":
    main()
