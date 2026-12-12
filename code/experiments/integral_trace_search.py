"""Exact integral PSD trace search on a small native coefficient lattice.

Run: python3 experiments/integral_trace_search.py
Uses only the Python standard library.

For n=8, p=17, omega=3, enumerate all nonzero symmetric integer matrices
M >= 0 with trace <= 6 and M*(1,omega,...,omega**7) = 0 modulo p.
Acquisition branches on diagonal and off-diagonal integer entries, applies
exact PSD-prefix tests, and completes columns with linear congruences.
Neither rank one nor a physical-vector parametrization is imposed.

The first feasible trace is 3. Before any physical-vector enumeration,
the replay extracts a native vector from that matrix. Independent checks
then compare all PSD solutions through trace 5 with vector outer products
and verify the rank-two solutions at trace 6. This is a finite exact replay;
it supplies no quasipolynomial bound for growing trace or dimension.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt
from time import perf_counter


def compositions(total, parts, prefix=()):
    if parts == 1:
        yield prefix + (total,)
    else:
        for value in range(1, total - parts + 2):
            yield from compositions(total - value, parts - 1, prefix + (value,))


def psd_rank(matrix):
    """Exact semidefinite LDL: zero pivots require a zero remaining row."""
    a = [list(map(Fraction, row)) for row in matrix]
    rank = 0
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot < 0:
            return None
        if pivot == 0:
            if any(a[k][j] for j in range(k + 1, len(a))):
                return None
            continue
        rank += 1
        for i in range(k + 1, len(a)):
            for j in range(i, len(a)):
                a[i][j] -= a[i][k] * a[k][j] / pivot
                a[j][i] = a[i][j]
    return rank


def native_psd(n, p, omega, trace):
    weights = tuple(pow(omega, i, p) for i in range(n))
    answers, work = {}, Counter()
    for size in range(1, min(n, trace) + 1):
        for sites in combinations(range(n), size):
            h = tuple(weights[i] for i in sites)
            for diagonal in compositions(trace, size):
                work["diagonal_patterns"] += 1
                a = [
                    [diagonal[i] if i == j else 0 for j in range(size)]
                    for i in range(size)
                ]

                def row(i):
                    if i:
                        work["psd_prefix_checks"] += 1
                        rank = psd_rank([line[: i + 1] for line in a[: i + 1]])
                        if rank is None:
                            work["psd_rejections"] += 1
                            return
                    if i == size - 1:
                        work["last_column_checks"] += 1
                        if sum(h[j] * a[i][j] for j in range(size)) % p:
                            return
                        matrix = [[0] * n for _ in range(n)]
                        for j in range(size):
                            for k in range(size):
                                matrix[sites[j]][sites[k]] = a[j][k]
                        matrix = tuple(map(tuple, matrix))
                        rank = psd_rank(a)
                        assert rank is not None and rank > 0
                        assert all(
                            sum(matrix[j][k] * weights[k] for k in range(n)) % p == 0
                            for j in range(n)
                        )
                        assert matrix not in answers
                        answers[matrix] = rank
                        work["feasible_rank_" + str(rank)] += 1
                        return
                    initial = sum(h[j] * a[i][j] for j in range(i + 1)) % p

                    def entry(j, residue):
                        limit = isqrt(diagonal[i] * diagonal[j])
                        if j == size - 1:
                            # The final entry in this column is fixed modulo p.
                            required = -residue * pow(h[j], -1, p) % p
                            first = -limit + (required + limit) % p
                            choices = range(first, limit + 1, p)
                        else:
                            choices = range(-limit, limit + 1)
                        for value in choices:
                            work[
                                "forced_entry_choices"
                                if j == size - 1
                                else "free_entry_choices"
                            ] += 1
                            a[i][j] = a[j][i] = value
                            new_residue = (residue + h[j] * value) % p
                            if j == size - 1:
                                assert new_residue == 0
                                row(i + 1)
                            else:
                                entry(j + 1, new_residue)

                    entry(i + 1, initial)

                row(0)
    return answers, work


def ball(n, cap, prefix=()):
    if not n:
        yield prefix
        return
    for value in range(-isqrt(cap), isqrt(cap) + 1):
        yield from ball(n - 1, cap - value * value, prefix + (value,))


def outer(x):
    return tuple(tuple(a * b for b in x) for a in x)


def main():
    started, n, p, omega, cap = perf_counter(), 8, 17, 3, 6
    assert pow(omega, n, p) == p - 1
    # Exact rank-by-rank determinant gate, avoiding floating-point exponentials.
    determinant_bound = max(Fraction(cap**k, k**k) for k in range(1, min(n, cap) + 1))
    assert determinant_bound < p
    print(
        f"INPUT n={n},p={p},omega={omega},cap={cap}; exact determinant bound={determinant_bound}<p"
    )
    all_answers, aggregate, first = {}, Counter(), None
    for trace in range(1, cap + 1):
        answers, work = native_psd(n, p, omega, trace)
        aggregate.update(work)
        all_answers[trace] = answers
        if answers and first is None:
            first = trace
        print(
            f"PSD trace={trace}: matrices={len(answers)}, ranks={dict(Counter(answers.values()))}, "
            f"work={dict(work)}",
            flush=True,
        )
    search_seconds = perf_counter() - started
    weights = tuple(pow(omega, i, p) for i in range(n))
    first_matrix = next(iter(all_answers[first]))
    pivot = next(i for i in range(n) if first_matrix[i][i])
    digit = isqrt(first_matrix[pivot][pivot])
    assert digit * digit == first_matrix[pivot][pivot]
    assert all(value % digit == 0 for value in first_matrix[pivot])
    extracted = tuple(value // digit for value in first_matrix[pivot])
    assert outer(extracted) == first_matrix
    assert sum(a * a for a in extracted) == first
    assert sum(a * b for a, b in zip(extracted, weights)) % p == 0
    print(
        f"DIRECT PSD EXTRACTION before physical reference: trace={first}, word={extracted}"
    )
    # Independent physical norms and parities are computed only now.
    physical = [
        x
        for x in ball(n, cap)
        if any(x) and sum(a * b for a, b in zip(x, weights)) % p == 0
    ]
    mu = min(sum(a * a for a in x) for x in physical)
    assert first == mu == 3
    for bound in range(1, 2 * mu):
        actual = {
            m for t, matrices in all_answers.items() if t <= bound for m in matrices
        }
        predicted = {outer(x) for x in physical if sum(a * a for a in x) <= bound}
        assert actual == predicted and all(psd_rank(m) == 1 for m in actual)
    matrix = next(m for m, rank in all_answers[2 * mu].items() if rank > 1)
    sites = [i for i in range(n) if matrix[i][i]]
    assert psd_rank(matrix) == 2
    minor = next(
        (i, j, matrix[i][i] * matrix[j][j] - matrix[i][j] ** 2)
        for i, j in combinations(sites, 2)
        if matrix[i][i] * matrix[j][j] - matrix[i][j] ** 2 > 0
    )
    print(
        f"POST-SEARCH physical check: minimum={mu}, minimum vectors="
        f"{sum(sum(a * a for a in x) == mu for x in physical)}; exact outer-product equality through trace5"
    )
    print(
        f"RANK2 trace6: sites={sites}, principal matrix="
        f"{[[matrix[i][j] for j in sites] for i in sites]}, positive minor={minor}"
    )
    minimum_outers = {outer(x) for x in physical if sum(a * a for a in x) == mu}
    sums = {
        tuple(tuple(a + b for a, b in zip(row, other)) for row, other in zip(x, y))
        for x, y in combinations(minimum_outers, 2)
    }
    assert sums == {m for m, rank in all_answers[2 * mu].items() if rank == 2}
    print(
        f"POST-SEARCH rank2 crosscheck: all {len(sums)} matrices are distinct sums of two minimum outers"
    )
    print(
        f"PASS searchSeconds={search_seconds:.3f}, totalSeconds={perf_counter() - started:.3f}, "
        f"aggregate={dict(aggregate)}; no rank-one parametrization in acquisition"
    )


if __name__ == "__main__":
    main()
