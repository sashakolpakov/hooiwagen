"""Exact paired masks in the degree-4096 Vandermonde example."""
from collections import defaultdict
from itertools import combinations

from vandermonde_switch_shell import (
    BLOCKS, M, N, P, evaluate, jacobi, lower_shell, primitive_generator,
)


def reciprocal_quintics(degree, root):
    """Pin one signed atom, enumerate the other four using both syndromes."""
    group = [pow(root, j, P) for j in range(2 * degree)]
    assert len(set(group)) == 2 * degree
    inverse = [group[-j % len(group)] for j in range(len(group))]
    pairs = defaultdict(list)
    atoms = [j for j in range(1, 2 * degree) if j != degree]
    for a, b in combinations(atoms, 2):
        if b - a != degree:
            key = ((group[a] + group[b]) % P, (inverse[a] + inverse[b]) % P)
            pairs[key].append((a, b))
    anchored = 0
    for (u, v), lefts in pairs.items():
        rights = pairs.get(((-1 - u) % P, (-1 - v) % P), ())
        for a, b in lefts:
            for c, d in rights:
                # The sorted quadruple has a unique split after two terms.
                if b < c and len({j % degree for j in (a, b, c, d)}) == 4:
                    anchored += 1
    count, remainder = divmod(2 * degree * anchored, 5)
    assert not remainder and count > 0
    return count


def coefficient_product(multiplier, degree, terms):
    stride = N // degree
    word = [0] * N
    for j in terms:
        for i, coefficient in enumerate(multiplier):
            wraps, index = divmod(i + j * stride, N)
            word[index] += (-1 if wraps % 2 else 1) * coefficient
    return word


def checks_for(first_half):
    mask = sorted(set(first_half) | {j + BLOCKS // 2 for j in first_half})
    valuations, checks = {}, set(range(1, N, 2))
    for j in mask:
        u = 1 + 2 * M * j
        v = 2 * N - u
        old, new = (u, v) if u < N else (v, u)
        checks.remove(old)
        checks.add(new)
        valuations[old], valuations[new] = -1, 1
    # The ideal norm sums valuations over each fiber of a lower root.
    degree = 1
    while degree < N:
        norm = defaultdict(int)
        for u, sign in valuations.items():
            norm[u % (2 * degree)] += sign
        assert all(v == 0 for v in norm.values())
        degree *= 2
    return checks, mask


def verify(d, terms, lower_energy, lower_count, first_half, omega, multiplier):
    checks, mask = checks_for(first_half)
    assert len(mask) == 12 and len(checks) == N // 2
    assert not checks & {2 * N - u for u in checks}
    stride = N // d
    for side in (1, 2 * d - 1):
        rows = [side + 2 * d * i for i in range(stride)]
        added = [i for i, v in enumerate(rows) if v >= N and v in checks]
        assert len(added) == 6 and added == list(range(added[0], added[0] + 6))
    assert lower_energy <= 6 and lower_energy**d * P**4 < (stride // 2)**d
    word = coefficient_product(multiplier, d, terms)
    assert sum(v*v for v in word) == P * lower_energy
    assert all(evaluate(word, pow(omega, u, P)) == 0 for u in checks)
    print(f"positions={first_half}, plus antipodes; lower degree={d}; "
          f"normalized minimum={lower_energy}; raw squared minimum={P * lower_energy}; "
          f"shortest vectors={stride * lower_count}")


def main():
    g = primitive_generator(P)
    omega, multiplier = pow(g, (P - 1) // (2*N), P), jacobi(g)
    degree = M
    energy, shell = lower_shell(pow(omega, N // degree, P), 6)
    terms = tuple(a // 2 + (degree if a % 2 else 0) for a in shell[0])
    assert energy == 6
    verify(degree, terms, energy, len(shell), list(range(6)), omega, multiplier)
    degree *= 4
    beta = pow(omega, N // degree, P)
    count = reciprocal_quintics(degree, beta)
    terms = tuple(j % (2 * degree) for j in (0, 15, -15, 117, -117))
    assert all(sum(pow(beta, j * s, P) for j in terms) % P == 0 for s in (1, -1))
    # The elementary cases excluded in PAIRED_SWITCH_PLACEMENT.md show
    # all minimizers are signed words on five different coordinates.
    verify(degree, terms, 5, count, list(range(0, 24, 4)), omega, multiplier)


if __name__ == "__main__":
    main()
