"""Replay both one-residue unary readers in degree eight with exact arithmetic."""

from fractions import Fraction
from flint import fmpz, fmpz_mat

from check_smaller_prime_metric_recovery import (
    axes, dot, exact_first_shell, gram_schmidt, lll_rows, residue_kernel,
)


def value(word, point, modulus):
    result = 0
    for coefficient in reversed(word):
        result = (result*point + coefficient) % modulus
    return result


def read_trial(lattice, readings, prime, cap):
    pivot = next((i for i, v in enumerate(readings) if v % prime), None)
    if pivot is None:
        trial = lattice
    else:
        inverse = pow(readings[pivot], -1, prime)
        kernel = residue_kernel([v*inverse % prime for v in readings], pivot, prime)
        trial = lll_rows((fmpz_mat(kernel)*fmpz_mat(lattice)).tolist())
    _, levels, _ = gram_schmidt(trial)
    stop = max((i+1 for i, level in enumerate(levels) if level <= cap), default=0)
    assert stop <= 2
    if not stop:
        return set()
    _, shell = exact_first_shell(trial[:stop])
    return shell


def main():
    m = 8
    k = next(i for i in range(2**16, 2**16+2000, 2) if fmpz(i**m+1).is_prime())
    q = k**m+1
    d = -k % q
    s = pow(d, -1, q)
    square = q*q
    assert k > 2**(m+2)*m and pow(d,m,q) == q-1

    # All lattice rows are scaled by q, so the pole at d becomes integral.
    numerator = [(-1)**j * k**(m-1-j) for j in range(m)]
    lattice = lll_rows(axes(m,q) + [numerator])
    assert abs(int(fmpz_mat(lattice).det())) == q**(m-1)
    cap = Fraction(m*square, k*k)
    assert 2**(m+1)*cap*k < square and (2**(m+1)*cap/square)**m*q < 1

    def lifted(a):
        return (a-(pow(a,m,square)+1)*pow(m*a**(m-1),-1,q)) % square

    def regular(word, site):
        z = value(word, site, square)
        assert z % q == 0
        return z//q

    site = lifted(s)
    neighboring = lifted(pow(d,5,q))
    pole_values = [value(word,d,q) for word in lattice]
    neighbor_values = [regular(word,neighboring) for word in lattice]
    site_values = [regular(word,site) for word in lattice]
    shifted_values = [regular(word,pow(site,5,square)) for word in lattice]

    # For this q=k^m+1 fixture, k is public and the unit-index model has only
    # root rotations. The model supplies a small bank for each reading rule.
    adjacent = {pow(d,4*j,q)*pow((k+pow(d,5,q))*m*k**(m-1),-1,q) % q
                for j in range(2*m)}
    ordinary = {pow(s,4*j,q)*(k+s)*pow(k+pow(s,5,q),-1,q) % q
                for j in range(2*m)}
    assert len(adjacent) == len(ordinary) == m//2

    def solve(bank, numerators, denominators):
        answers = set()
        for candidate in sorted(bank | {0,1,2}):
            readings = [a-candidate*b for a,b in zip(numerators,denominators,strict=True)]
            answers.update(read_trial(lattice,readings,q,cap))
        best = min(dot(word,word) for word in answers)
        return best, {word for word in answers if dot(word,word) == best}

    first = solve(adjacent,neighbor_values,pole_values)
    second = solve(ordinary,shifted_values,site_values)
    grade, shell = exact_first_shell(lattice)
    assert first == second == (grade,shell)
    assert grade == dot(numerator,numerator) and len(shell) == 2*m
    print(f"Degree {m}, public offset {k}, {q.bit_length()}-bit prime")
    print(f"Both four-value banks recover all {len(shell)} shortest words at {Fraction(grade,square)}")


if __name__ == "__main__":
    main()
