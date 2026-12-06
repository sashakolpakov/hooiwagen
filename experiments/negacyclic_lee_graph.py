"""Exact coefficient-graph SVP using Berlekamp's odd Lee syndromes."""

from itertools import product
from math import isqrt
from random import Random

from flint import nmod_mat, nmod_poly


def order_root(n, p):
    for base in range(2, p):
        root = pow(base, (p - 1) // (2 * n), p)
        if pow(root, n, p) == p - 1:
            return root
    raise ValueError("missing primitive root")


def syndromes(word, root, count, prime):
    polynomial = nmod_poly(word, prime)
    return [int(polynomial(pow(root, 2*j + 1, prime))) for j in range(count)]


def pade(series, k, p):
    # Fix the denominator's constant term at one. A smaller true degree
    # can leave free variables. Any solution gives the same reduced ratio.
    rows = [[series[m - j] for j in range(1, k + 1)] + [-series[m]]
            for m in range(k + 1, 2*k + 1)]
    matrix, rank = nmod_mat(rows, p).rref()
    denominator = [1] + [0] * k
    for i in range(rank):
        pivot = next(j for j in range(k + 1) if matrix[i, j])
        if pivot == k:
            return None
        denominator[pivot + 1] = int(matrix[i, k])
    numerator = [sum(denominator[j] * series[m-j] for j in range(m+1)) % p
                 for m in range(k+1)]
    a, b = nmod_poly(numerator, p), nmod_poly(denominator, p)
    common = a.gcd(b)
    return a // common, b // common


def decode(n, p, root, checks):
    k = len(checks)
    assert 1 <= k <= n and 2*k < p and pow(root, n, p) == p-1
    series = [1]
    for m in range(1, 2*k + 1):
        value = sum(2*checks[j] * series[m-2*j-1] for j in range((m+1)//2))
        series.append(value * pow(m, -1, p) % p)
    ratio = pade(series, k, p)
    if ratio is None:
        return None
    _, denominator = ratio
    word = [0] * n
    for index in range(2*n):
        locator = pow(root, index, p)
        factor = nmod_poly([1, -locator], p)
        while denominator.degree() and denominator(pow(locator, -1, p)) == 0:
            denominator = denominator // factor
            word[index % n] += 1 if index < n else -1
    if denominator.degree() or sum(map(abs, word)) > k:
        return None
    return word if syndromes(word, root, k, p) == checks else None


def input_representative(word, p, root, k):
    n = len(word)
    kernel = nmod_poly([1], p)
    for j in range(k):
        kernel *= nmod_poly([-pow(root, 2*j + 1, p), 1], p)
    rng = Random(1907)
    cover = nmod_poly([rng.randrange(p) for _ in range(n-k)], p)
    dense = nmod_poly(word, p) + kernel * cover
    return [int(dense[i]) for i in range(n)]


def solve_monomial_graph(n, p, root, k, weight, representative):
    checks = syndromes(representative, root, k, p)
    error = decode(n, p, root, checks)
    if error is None:
        return None
    squared = sum(x*x for x in error) + weight
    if squared > min(2*k, 2*weight-1, weight+k):
        return None
    return squared, error


def small_check():
    n, p, k = 8, 17, 3
    root = order_root(n, p)
    # Check every signed Lee ball word, including repeated locators.
    states = {tuple([0]*n)}
    for _ in range(k):
        new = set(states)
        for word in states:
            for j, sign in product(range(n), (1, -1)):
                v = list(word)
                v[j] += sign
                new.add(tuple(v))
        states = new
    all_checks = {tuple(syndromes(list(v), root, k, p)): v for v in states}
    assert len(all_checks) == len(states)
    for checks in product(range(p), repeat=k):
        expected = all_checks.get(checks)
        assert decode(n, p, root, list(checks)) == (list(expected) if expected is not None else None)

    word = [1, 0, 0, 0, 0, -1, 0, 0]
    representative = input_representative(word, p, root, k)
    answer, recovered = solve_monomial_graph(n, p, root, k, k, representative)
    # Independent search in the full rank-two lattice through that energy.
    weights = [1]*n + [k]*n
    original = [0]*(2*n)
    graph_values = syndromes(representative, root, k, p)
    costs = []

    def visit(index, remaining):
        if index == len(weights):
            if remaining == answer:
                return
            first = syndromes(original[:n], root, k, p)
            second = syndromes(original[n:], root, k, p)
            if all((a-h*b) % p == 0 for a, b, h in zip(first, second, graph_values)):
                costs.append(answer-remaining)
            return
        bound = isqrt(remaining // weights[index])
        for value in range(-bound, bound + 1):
            original[index] = value
            visit(index + 1, remaining - weights[index]*value*value)

    visit(0, answer)
    assert answer == min(costs) == 5 and costs.count(answer) == 16 and recovered == word
    print(f"n={n} tested_syndromes={p**k} Lee_ball={len(states)} graph_minimum={answer} minimizers=16")


def large_check():
    n, p, k = 256, 12289, 96
    root = order_root(n, p)
    positions = Random(71).sample(range(n), 73)
    word = [0]*n
    for i, j in enumerate(positions):
        word[j] = (1 if i % 2 else -1) * (1 if i < 70 else 2)
    representative = input_representative(word, p, root, k)
    answer, recovered = solve_monomial_graph(n, p, root, k, k, representative)
    assert recovered == word and answer == 178 and sum(map(bool, representative)) > 240
    print(f"n={n} checks={k} nonzero_given_coefficients={sum(map(bool, representative))} "
          f"recovered_support={sum(map(bool, recovered))} graph_minimum={answer} minimizers={2*n}")


if __name__ == "__main__":
    small_check()
    large_check()
