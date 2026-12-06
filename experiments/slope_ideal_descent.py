"""Recover half-degree lines from cofactor ideals and a relative norm ball.

Every search takes the Gram and a cofactor norm bound as input. The final
full-dimensional enumeration independently verifies all recovered minimizers.
"""

from ast import literal_eval
from itertools import product
from math import gcd
from subprocess import run

from sympy import Matrix, Rational, diag, eye, n_order, primerange, zeros
from sympy.matrices.normalforms import hermite_normal_form

from blind_small_glue_frames import sphere
from dyadic_counterexample import make_gram
from invariant_gram_recovery import flint_matrix, integral_multiple, reduced_coordinates
from nonfree_minima import enumerate_ball
from projective_residue_descent import integer_kernel


def multiplication(word):
    n = word.rows
    return Matrix(n, n, lambda i, j: word[i-j] if i >= j else -word[n+i-j])


def kernel(matrix):
    _, integral = integral_multiple(matrix)
    return Matrix(integer_kernel(flint_matrix(integral)).tolist())


def cofactor_ideals(n, bound):
    """List C/sigma(C) and its product with its conjugate for this norm cap."""
    # The prime over 2 is fixed. Every odd prime ideal has norm at least 2n+1.
    assert bound < (2*n+1)**2
    primes = [(p, int(n_order(p, 2*n))) for p in primerange(3, bound+1)]
    eligible = [p for p, f in primes if p**f <= bound]
    assert all(n_order(p, 2*n) == 1 for p in eligible)
    roots = [(p, w) for p in eligible for w in range(1, p) if pow(w, n, p) == p-1]
    program = [
        f"n={n};nf=nfinit(x^n+1);",
        "showmat(M)={my(d=denominator(M));print([d,vector(n,i,Vec((d*M)[i,]))])};",
    ]
    for p, w in roots:
        program.append(
            f"J=idealdiv(nf,idealhnf(nf,{p},x-{w}),idealhnf(nf,{p},x+{w}));"
            "showmat(J);showmat(idealmul(nf,J,nfgaloisapply(nf,-x^(n-1),J)));"
        )
    process = run(["gp", "-fq"], input="\n".join(program), capture_output=True,
                  text=True, check=True)
    assert not process.stderr, process.stderr
    matrices = []
    for line in process.stdout.splitlines():
        denominator, rows = literal_eval(line)
        matrices.append(Matrix(rows)/denominator)
    assert len(matrices) == 2*len(roots)
    return [(eye(n), eye(n))] + list(zip(matrices[::2], matrices[1::2]))


def real_ratio_ball(basis, conjugation, sigma, radius_squared):
    n = basis.rows
    one = eye(n)[:, 0]
    real = basis * kernel((conjugation-eye(n))*basis)
    real *= reduced_coordinates(real.T*real)
    gram = real.T*real
    center = gram.inv()*real.T*one
    assert real*center == one and real.cols == n//2
    for cost, coordinates in sphere(gram, -center, radius_squared, {"points": 0}):
        ratio = real*Matrix(coordinates)
        assert (ratio-one).dot(ratio-one) == cost
        product = multiplication(ratio)
        if product*sigma*ratio == one and product.is_positive_definite:
            yield ratio, cost


def normalized_slopes(ideal, abs_square, sigma):
    n = ideal.rows
    one = eye(n)[:, 0]
    gram = ideal.T*multiplication(abs_square).inv()*ideal
    assert gram == gram.T and gram.det() == 1 and all(x.is_Integer for x in gram)
    change = reduced_coordinates(gram)
    reduced = change.T*gram*change
    for cost, coordinates in sphere(reduced, [0]*n, 1, {"points": 0}):
        if cost != 1:
            continue
        slope = ideal*change*Matrix(coordinates)
        action = multiplication(slope)
        assert action*action.T[:, 0] == abs_square
        if action*sigma*slope == one:
            yield slope


def slope_lines(ideal, abs_square, sigma):
    for slope in normalized_slopes(ideal, abs_square, sigma):
        line = kernel(multiplication(slope)*sigma-eye(ideal.rows))
        assert line.cols == ideal.rows//2
        yield hermite_normal_form(line)


def shortest_words(basis, gram):
    restricted = basis.T*gram*basis
    basis = basis*reduced_coordinates(restricted)
    reduced = basis.T*gram*basis
    cap = min(reduced.diagonal())
    rows = [[int(x) for x in row] for row in reduced.tolist()]
    points, _ = enumerate_ball(rows, int(cap))
    costs = [(tuple(basis*Matrix(z)), int((Matrix(z).T*reduced*Matrix(z))[0]))
             for z in points]
    best = min(q for _, q in costs)
    return best, {v for v, q in costs if q == best}


def rank_one_example():
    base = Matrix(make_gram())
    n = base.rows
    scale = 2**20
    gram = scale*base + eye(n)
    assert gcd(*(int(x) for x in gram)) == 1
    one = eye(n)[:, 0]
    sigma = diag(*[(-1)**j for j in range(n)])
    conjugation = Matrix.hstack(one, *[-eye(n)[:, n-j] for j in range(1, n)])
    alpha_ratio = gram*(sigma*gram*sigma).inv()
    inv_ratio = alpha_ratio.inv()
    radius_squared = Rational(81, 100)
    ideals = cofactor_ideals(n, 8*n)
    best, winners, seen, ratio_count = None, set(), set(), 0
    for ideal, hermitian_ideal in ideals:
        for ratio, _ in real_ratio_ball(alpha_ratio*hermitian_ideal, conjugation,
                                        sigma, radius_squared):
            ratio_count += 1
            for line in slope_lines(ideal, inv_ratio*ratio, sigma):
                key = tuple(line)
                if key in seen:
                    continue
                seen.add(key)
                cost, points = shortest_words(line, gram)
                if best is None or cost < best:
                    best, winners = cost, points
                elif cost == best:
                    winners.update(points)
    assert best is not None
    direct, check = shortest_words(eye(n), gram)
    assert (best, winners) == (direct, check) and best == 10*scale+3
    base_best, base_words = shortest_words(eye(n), base)
    assert base_best == 10 and base_words == winners and len(winners) == 64
    # Strict margin for the limiting primitive-metric family T*base+Id.
    limit_costs = set()
    for word in winners:
        action = multiplication(Matrix(word))
        profile = base*action*action.T[:, 0]
        ratio = multiplication(sigma*profile).inv()*profile
        limit_costs.add((ratio-one).dot(ratio-one))
        assert Matrix(word).dot(Matrix(word)) == 3
    assert max(limit_costs) < radius_squared
    print(f"degree {n}, primitive Gram, scale {scale}, cofactor bound {8*n}")
    print(f"{len(ideals)} candidate ideals, {ratio_count} positive ratios, "
          f"{len(seen)} distinct half-degree lines")
    print(f"minimum {best}, all {len(winners)} minimizers agree with full enumeration")
    print("limiting squared ratio distances:", sorted({round(float(x), 8) for x in limit_costs}))


def rank_two_example():
    n = 8
    unit = eye(n)
    one, zeta = unit[:, 0], unit[:, 1]
    sigma = diag(*[(-1)**j for j in range(n)])
    theta = zeta-unit[:, n-1]
    shear = multiplication(one+unit[:, 2])
    scale = 4096
    transform = Matrix.vstack(Matrix.hstack(unit, -shear), Matrix.hstack(zeros(n), unit))
    gram = transform.T*diag(*([scale+1]*n + [scale]*n))*transform

    # With J=R and a positive unit as multiplicative center, D/center=R.
    # Its coefficient ball about 1 of radius 9/10 consists of 1 alone.
    rel_unit = multiplication(one-theta).inv()*(one+theta)
    assert multiplication(rel_unit).det() == 1
    assert multiplication(rel_unit)*sigma*rel_unit == one
    centers = [one, multiplication(rel_unit)*rel_unit]
    slopes = [k for center in centers for k in normalized_slopes(unit, center, sigma)]
    assert len(slopes) == 4

    direct, all_words = shortest_words(eye(2*n), gram)
    assert direct == scale and len(all_words) == 2*n
    base_lines = []
    for k in slopes:
        half = kernel(multiplication(k)*sigma-unit)
        base_lines += [Matrix.vstack(half, zeros(n, half.cols)),
                       Matrix.vstack(zeros(n, half.cols), half)]

    for eta, sign in [(one, 1), (zeta, -1)]:
        lines = {tuple(line): line for line in base_lines}
        for a, pivot, c in product(slopes, repeat=3):
            b = sign*pivot
            if a == b or c == a or c == b:
                continue
            ratio = multiplication(eta)*sigma*multiplication(c-a).inv()*(b-c)
            equations = Matrix.vstack(Matrix.hstack(unit, -multiplication(ratio)),
                                      Matrix.hstack(zeros(n), unit-multiplication(pivot)*sigma))
            line = hermite_normal_form(kernel(equations))
            assert line.cols == n//2
            lines[tuple(line)] = line
        answers = [shortest_words(line, gram) for line in lines.values()]
        least = min(cost for cost, _ in answers)
        winners = set().union(*(words for cost, words in answers if cost == least))
        if sign == 1:
            assert least > direct
        else:
            assert (least, winners) == (direct, all_words)
        label = "1" if sign == 1 else "zeta"
        print(f"rank 2, degree {n}, multiplier {label}: {len(lines)} dimension-{n//2} "
              f"lines, minimum {least}, {len(winners)} minimizers")


if __name__ == "__main__":
    rank_one_example()
    rank_two_example()
