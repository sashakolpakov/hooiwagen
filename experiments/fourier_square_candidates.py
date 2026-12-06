"""Recover short ideal words by exact rational prefix tests and field square roots."""

from fractions import Fraction
from itertools import product
from subprocess import run

from flint import arb
from sympy import Matrix, Rational, eye
from sympy.matrices.normalforms import hermite_normal_form
from z3 import Real, Solver, Sum, sat, unsat

from conductor_operator_lift import signed_shift
from invariant_gram_recovery import integral_multiple
from nonfree_minima import enumerate_ball


def multiplication(word):
    degree = word.rows
    scalar = signed_shift(degree)
    return Matrix.hstack(*(scalar**j * word for j in range(degree)))


def ideal_product(left, right):
    columns = [multiplication(left[:, j]) * right for j in range(left.cols)]
    scale, integral = integral_multiple(Matrix.hstack(*columns))
    return hermite_normal_form(integral) / scale


def integral(matrix):
    return all(x.is_Integer for x in matrix)


def phase_gauge(basis, alpha):
    degree = basis.rows
    one = eye(degree)[:, 0]
    square_ideal = ideal_product(basis, basis)
    if integral(multiplication(alpha) * square_ideal):
        return one
    scalar = signed_shift(degree)
    conjugation = Matrix.hstack(*(scalar**(-j) * one for j in range(degree)))
    # In the coefficient norm, the conjugate of the trace dual is I^{-1}.
    direction = ideal_product(conjugation * basis, conjugation * basis.inv().T)
    gram = direction.T * direction
    assert gram.det() == 1 and integral(gram)
    units, _ = enumerate_ball([[int(x) for x in row] for row in gram.tolist()], 1)
    assert units, "The fixture needs a norm-one phase"
    phase = direction * Matrix(units[0])
    assert multiplication(phase) * conjugation * phase == one
    assert integral(multiplication(alpha) * multiplication(phase) * square_ideal)
    return phase


def prefix_candidates(degree, energy, *, zero_sites=()):
    """Test feasibility in a rational enlargement of the Fourier convex hull."""
    mass = 2 * energy
    denominator = 32 * mass
    cosines = []
    for j in range(2*degree):
        value = denominator * (arb(j) / degree).cos_pi()
        nearest = (value + arb(1)/2).floor().unique_fmpz()
        assert nearest is not None
        cosines.append(int(nearest))
    zero = (0,) * degree
    atoms = {zero}
    for k, phase in product(range(1, 2*degree, 2), range(4)):
        atoms.add(tuple(cosines[(k*j - phase*(degree//2)) % (2*degree)]
                        for j in range(degree)))
    atoms = sorted(atoms)
    weights = [Real(f"weight_{i}") for i in range(len(atoms))]
    solver = Solver()
    solver.add(Sum(weights) == 1, *(w >= 0 for w in weights))
    predictions = [mass * Sum([weight * atom[j] for weight, atom in zip(weights, atoms)])
                   for j in range(degree)]
    counts = [0] * degree
    candidates = []

    def visit(prefix):
        if len(prefix) == degree:
            candidates.append(prefix)
            return
        j = len(prefix)
        digits = (0,) if j in zero_sites else range(-energy, energy+1)
        for digit in digits:
            solver.push()
            error = denominator * digit - predictions[j]
            solver.add(16*error <= denominator, -16*error <= denominator)
            decision = solver.check()
            if decision == sat:
                counts[j] += 1
                visit((*prefix, digit))
            else:
                assert decision == unsat
            solver.pop()

    visit(())
    return candidates, counts


def field_roots(candidates, factor, *, conductor=None):
    degree = factor.rows
    # All interpolated PARI expressions are generated from rational coefficients.
    def polynomial(word):
        return "(" + "+".join(f"({x})*y^{j}" for j, x in enumerate(word)) + ")"

    modulus = f"y^{degree}+1" if conductor is None else f"polcyclo({conductor},y)"
    lines = [f"f={modulus}", "nf=nfinit(f)", f"c=Mod({polynomial(factor)},f)"]
    for candidate in candidates:
        if not any(candidate):
            continue
        lines.append(f"r=nfroots(nf,x^2-Mod({polynomial(candidate)},f)/c);"
                     f"for(j=1,#r,print(vector({degree},i,polcoef(lift(r[j]),i-1))))")
    # The degree-128 field initialization exceeds PARI's default stack.
    result = run(["gp", "-fq", "-s", "128M"], input=";\n".join(lines) + ";\n", text=True,
                 capture_output=True, check=True)
    assert not result.stderr, result.stderr
    return [Matrix([Rational(Fraction(x.strip())) for x in line.strip()[1:-1].split(",")])
            for line in result.stdout.splitlines() if line.strip()]


def replay():
    degree = 4
    energy = 2
    scalar = signed_shift(degree)
    generator = 2*eye(degree) + scalar
    # The supplied chart even has a fractional ideal and a scrambled integer basis.
    chart = eye(degree)
    chart[1, 3], chart[2, 0] = 4, -3
    basis = generator * chart / 3
    gram = chart.T * chart
    power_gram = basis.inv().T * gram * basis.inv()
    alpha = power_gram[:, 0]
    assert multiplication(alpha) == power_gram
    assert not integral(power_gram * ideal_product(basis, basis))
    phase = phase_gauge(basis, alpha)
    factor = multiplication(alpha) * phase
    candidates, counts = prefix_candidates(degree, energy)
    inverse_basis = basis.inv()
    actual = set()
    for root in field_roots(candidates, factor):
        coordinates = inverse_basis * root
        if integral(coordinates) and (coordinates.T * gram * coordinates)[0] <= energy:
            actual.add(tuple(coordinates))
    direct, _ = enumerate_ball([[int(x) for x in row] for row in gram.tolist()], energy)
    assert actual == set(direct) and len(actual) == 32
    print(f"degree={degree} threshold={energy} nontrivial_phase=True "
          f"accepted_prefixes={counts} field_tags={len(candidates)} "
          f"verified_nonzero_words={len(actual)}")


if __name__ == "__main__":
    replay()
