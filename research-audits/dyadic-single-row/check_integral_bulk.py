"""Check integral partial graph prices and the full shortest shell at degree eight.

Run with python3 check_integral_bulk.py. The search uses the standard library.
"""

from collections import Counter
from math import isqrt


S = (3, 1, 0, 2, 0, 6, 2, 2)
N = len(S)
Q = 8
CAP = 14


def column(j):
    return tuple(S[i - j] if i >= j else -S[N + i - j] for i in range(N))


COLUMNS = tuple(column(j) for j in range(N))


def centered(x):
    return (x + Q // 2) % Q - Q // 2


def full_shell():
    """Enumerate every nonzero (u,v) of the full graph through CAP."""
    grades = Counter()
    labels = set()
    search_count = 0

    def extend(j, energy, evaluation):
        nonlocal search_count
        if j == N:
            search_count += 1
            # sqrt(CAP) < Q/2, so there is at most one eligible v per u.
            v = tuple(centered(c) for c in evaluation)
            grade = energy + sum(a * a for a in v)
            if 0 < grade <= CAP:
                grades[grade] += 1
                labels.add(sum((a % 2) << i for i, a in enumerate(v)))
            return
        bound = isqrt(CAP - energy)
        for u in range(-bound, bound + 1):
            extend(j + 1, energy + u * u,
                   tuple(a + u * b for a, b in zip(evaluation, COLUMNS[j])))

    extend(0, 0, (0,) * N)
    return search_count, grades, sorted(labels)


def partial_prices(k):
    """Exact nonzero cost for all carry labels, retaining the first k graph rows."""
    assert 0 < k < N
    zero = (0,) * k
    states = {(zero, False): 0}
    for col in COLUMNS:
        next_states = {}
        for (residue, used), energy in states.items():
            for u in range(-Q // 2, Q // 2 + 1):
                total = energy + u * u
                new = tuple((a + u * b) % Q for a, b in zip(residue, col))
                key = new, used or u != 0
                if total < next_states.get(key, 10**6):
                    next_states[key] = total
        states = next_states

    prices = {}
    for mask in range(1 << N):
        # v_1,...,v_n mod 2 lie in the even-parity ideal (1+X) mod 2.
        if mask.bit_count() % 2:
            continue
        tail_cost = (mask >> k).bit_count()
        best = 10**6
        for (residue, used), energy in states.items():
            if any((mask >> i) % 2 != a % 2 for i, a in enumerate(residue)):
                continue
            total = energy + tail_cost + sum(centered(a) ** 2 for a in residue)
            if not used and total == 0:
                # One free tail site can take v=2. A nonzero u=0 mod Q
                # would already cost Q^2, so omitted high u lifts cannot win.
                total = 4
            best = min(best, total)
        prices[mask] = best
    return prices


def main():
    searched, grades, labels = full_shell()
    assert grades == {14: 16} and labels == [51, 102, 153, 204]
    print(f"full graph: {searched} first tracks through {CAP}, grades {dict(grades)}")
    print(f"folded minimum {2 * CAP}, occupied binary carry labels {labels}")
    for k in (1, 2, 3, 4):
        prices = partial_prices(k)
        assert max(prices.values()) < Q * Q
        passing = {m for m, v in prices.items() if v <= CAP}
        assert set(labels) <= passing and len(prices) == 128
        print(f"{k} retained rows: {len(passing)}/128 at folded cap {2 * CAP}, "
              f"{len(passing) - len(labels)} false labels, "
              f"folded price range {2 * min(prices.values())}..{2 * max(prices.values())}")


if __name__ == "__main__":
    main()
