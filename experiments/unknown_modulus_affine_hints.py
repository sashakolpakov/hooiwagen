"""Check implicit-modulus recovery on the degree-four coefficient cube.

Run with python3 experiments/unknown_modulus_affine_hints.py.
The small-modulus decoder is exact coordinate rounding on this lattice.
"""
from functools import reduce
from itertools import combinations, product
from math import factorial, gcd

from sympy import Matrix, ZZ, divisors, factorint
from sympy.matrices.normalforms import smith_normal_decomp

from gauging_modular_controls import remove_common_support, rough_digits


def rough_readings(offset, directions, bound):
    dimension, columns = directions.shape
    digits = range(-bound, bound + 1)
    small_support = factorial(2 * bound)
    answers = set()
    cost = 0
    for size in range(min(dimension, columns) + 1):
        for rows in combinations(range(dimension), size):
            for cols in combinations(range(columns), size):
                pivot = directions.extract(rows, cols)
                delta = int(pivot.det())
                if not delta:
                    continue
                if size:
                    extension = directions[:, list(cols)] * pivot.adjugate()
                for chosen in product(digits, repeat=size):
                    nums = delta * offset
                    if size:
                        rhs = Matrix([b-offset[i] for i, b in zip(rows, chosen)])
                        nums += extension * rhs
                    nums = tuple(map(int, nums))
                    if all(v % delta == 0 and abs(v // delta) <= bound for v in nums):
                        answers.add(tuple(v // delta for v in nums))
                    trials = {abs(v - delta*b) for v in nums for b in digits if v != delta*b}
                    rough = {remove_common_support(t, small_support * abs(delta)) for t in trials}
                    for seed in rough - {1}:
                        found, tests = rough_digits(nums, delta, seed, bound)
                        answers.update(found)
                        cost += tests
    return answers, cost


def cokernel_test(offset, directions):
    if directions.cols:
        smith, left, _ = smith_normal_decomp(directions, domain=ZZ)
        orders = [abs(int(smith[i,i])) for i in range(min(directions.shape)) if smith[i,i]]
    else:
        orders, left = [], Matrix.eye(directions.rows)

    def possible(word, *, prime_only):
        z = tuple(map(int, left * (Matrix(word) - offset)))
        content = abs(reduce(gcd, z[len(orders):], 0))
        if not content:
            return True
        choices = factorint(content) if prime_only else divisors(content)
        limit = 5 if prime_only else 8
        return any(m >= limit and all(z[i] % gcd(m,d) == 0 for i,d in enumerate(orders))
                   for m in choices)
    return possible


def run(name, offset, directions):
    box = list(product(range(-2, 3), repeat=4))
    ball = {w for w in box if sum(b*b for b in w) <= 4}
    large, work = rough_readings(offset, directions, 2)
    possible = cokernel_test(offset, directions)
    assert large == {w for w in box if possible(w, prime_only=True)}
    small = set()
    for m in range(8, 33):
        for coeff in product(range(m), repeat=directions.cols):
            v = offset + directions * Matrix(directions.cols, 1, coeff)
            small.add(tuple((int(x)+m//2) % m - m//2 for x in v))
    wanted = {w for w in ball if possible(w, prime_only=False)}
    got = {w for w in (small | large) & ball if possible(w, prime_only=False)}
    assert got == wanted
    least = min((sum(x*x for x in w) for w in got if any(w)), default=None)
    print(name, "large readings", len(large), "gcd tests", work,
          "covered ball", len(got), "least nonzero", least)


if __name__ == "__main__":
    run("smooth", Matrix([8,1,0,0]), Matrix.zeros(4,0))
    run("rank drop at 11", Matrix([0,-1,9,-3]), Matrix([[1,1],[1,12],[2,2],[3,25]]))
    run("61-bit discrepancy", Matrix([1,0,0,2**61-1]), Matrix([0,1,1,0]))
    run("empty through cap", Matrix([3,4,3,5]), Matrix.zeros(4,0))
