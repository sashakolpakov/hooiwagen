"""Read integer autocorrelations on the physical energy shell. Needs python-flint."""

import argparse
from collections import defaultdict
from itertools import product
from math import comb, gcd, isqrt, prod

from flint import fmpq_mat


def cycles(n, lag):
    unseen = set(range(n))
    while unseen:
        i = min(unseen)
        orbit = []
        while i in unseen:
            unseen.remove(i)
            orbit.append(i)
            i = (i + lag) % n
        yield orbit


def transfer(n, lag, bound, modulus, weights, order, backtrack=False):
    # Remember the first and previous digits only along the active cycle.
    table = {(0, 0, 0, 0, 0): [1] + [0] * order}
    history = []
    offsets = {}
    for orbit in cycles(n, lag):
        for j, site in enumerate(orbit):
            parents = defaultdict(list) if backtrack else None
            new = {}
            for state, moments in table.items():
                energy, correlation, residue, first, last = state
                r = isqrt(bound - energy)
                for digit in range(-r, r + 1):
                    if j == 0:
                        value, start = correlation, digit
                    else:
                        sign = 1 if orbit[j - 1] < site else -1
                        value, start = correlation + sign * last * digit, first
                    end = digit
                    if j + 1 == len(orbit):
                        sign = 1 if site < orbit[0] else -1
                        value += sign * digit * start
                        start = end = 0
                    delta = digit * weights[site]
                    dest = (
                        energy + digit * digit,
                        value,
                        (residue + delta) % modulus,
                        start,
                        end,
                    )
                    if dest not in new:
                        new[dest] = [0] * (order + 1)
                    acc = new[dest]
                    if delta not in offsets:
                        offsets[delta] = [
                            [comb(k, h) * delta ** (k - h) for h in range(k + 1)]
                            for k in range(order + 1)
                        ]
                    for k, coefs in enumerate(offsets[delta]):
                        acc[k] += sum(c * v for c, v in zip(coefs, moments))
                    if parents is not None:
                        parents[dest].append((state, digit))
            table = new
            if parents is not None:
                history.append((site, parents))
    return table, history


def accepted_bins(table, weights, p, modulus, order):
    square_sum = sum(c * c for c in weights)
    inverse = pow(p, -1, modulus)
    result = {}
    for (e, lag_value, residue, _, _), moments in table.items():
        cap = isqrt(e * square_sum) // p
        assert 2 * cap < modulus
        t = (residue * inverse + modulus // 2) % modulus - modulus // 2
        if abs(t) > cap:
            continue
        dest = result.setdefault((e, lag_value), [0] * (order + 1))
        for k in range(order + 1):
            numerator = sum(
                comb(k, i) * (-p * t) ** (k - i) * moments[i] for i in range(k + 1)
            )
            divisor = modulus**k
            assert numerator % divisor == 0
            dest[k] += numerator // divisor
    return result


def atom_cap(moments, degree):
    if not moments or not moments[0]:
        return 0
    # Minimize the squared polynomial price with constant coefficient one.
    indices = []
    for i in range(1, degree + 1):
        take = indices + [i]
        gram = fmpq_mat([[moments[a + b] for b in take] for a in take])
        if gram.det():
            indices.append(i)
    if not indices:
        return moments[0]
    gram = fmpq_mat([[moments[a + b] for b in indices] for a in indices])
    cross = fmpq_mat([[moments[i]] for i in indices])
    upper = moments[0] - (cross.transpose() * gram.solve(cross))[0, 0]
    return int(upper.floor())


def recover_words(n, lag, lag_values, energy, weights, p, modulus, limit):
    counts, history = transfer(n, lag, energy, modulus, weights, 0, True)
    cap = isqrt(energy * sum(c * c for c in weights)) // p
    inverse = pow(p, -1, modulus)
    ends = [
        state
        for state in counts
        if state[0] == energy
        and state[1] in lag_values
        and abs((state[2] * inverse + modulus // 2) % modulus - modulus // 2) <= cap
    ]
    total = sum(counts[state][0] for state in ends)
    assert total <= limit
    y = [0] * n

    def visit(layer, state):
        if not layer:
            if sum(c * a for c, a in zip(weights, y)) % p == 0:
                yield tuple(y)
            return
        site, parents = history[layer - 1]
        for previous, digit in parents[state]:
            y[site] = digit
            yield from visit(layer - 1, previous)

    return total, [word for state in ends for word in visit(n, state)]


def audit_shells(n, bound, weights, p, modulus, order, all_bins):
    native = [set() for _ in range(bound + 1)]
    measured = [defaultdict(lambda: [0] * (order + 1)) for _ in all_bins]
    square_sum = sum(c * c for c in weights)
    inverse = pow(p, -1, modulus)

    def scan(prefix, e):
        if len(prefix) == n:
            raw = sum(c * x for c, x in zip(weights, prefix))
            if raw % p == 0:
                native[e].add(tuple(prefix))
            t = (raw * inverse + modulus // 2) % modulus - modulus // 2
            if abs(t) > isqrt(e * square_sum) // p:
                return
            discrepancy = (raw - p * t) // modulus
            powers = [discrepancy**k for k in range(order + 1)]
            extended = prefix + [-a for a in prefix]
            for j, local in enumerate(measured, 1):
                a = sum(x * extended[i + j] for i, x in enumerate(prefix))
                target = local[e, a]
                for k, v in enumerate(powers):
                    target[k] += v
            return
        r = isqrt(bound - e)
        for digit in range(-r, r + 1):
            scan([*prefix, digit], e + digit * digit)

    scan([], 0)
    assert all(dict(local) == bins for local, bins in zip(measured, all_bins))
    return native


def centered_weights(n, p, omega):
    return [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]


def profile_grades(n, p, omega, bound, modulus, degree, tuple_cap=10000):
    """Yield grade, full norm candidates and the original conditional moment bins."""
    weights = centered_weights(n, p, omega)
    assert pow(omega, n, p) == p - 1 and gcd(modulus, p) == 1
    all_bins = []
    upper = []
    for lag in range(1, n // 2):
        table, _ = transfer(n, lag, bound, modulus, weights, 2 * degree)
        bins = accepted_bins(table, weights, p, modulus, 2 * degree)
        all_bins.append(bins)
        upper.append({key: atom_cap(moments, degree) for key, moments in bins.items()})
    multipliers = [(pow(omega, j, p) + pow(omega, -j, p)) % p for j in range(1, n // 2)]
    for e in range(1, bound + 1):
        lists = [
            [a for a in range(-e, e + 1) if caps.get((e, a), 0) >= 2 * n]
            for caps in upper
        ]
        space = prod(map(len, lists))
        if space > tuple_cap:
            raise ValueError(f"Grade {e} needs {space} norm tuples (cap {tuple_cap})")
        profiles = [
            row
            for row in product(*lists)
            if (e + sum(c * a for c, a in zip(multipliers, row))) % p == 0
        ]
        print(
            f"n={n} e={e}: {space} coordinate tuples, {len(profiles)} pass the native norm row"
        )
        yield e, profiles, all_bins


def run(n, p, omega, bound, modulus, degree, audit=False):
    weights = centered_weights(n, p, omega)
    for e, profiles, all_bins in profile_grades(n, p, omega, bound, modulus, degree):
        if not profiles:
            continue
        bins_to_recover = [{row[i] for row in profiles} for i in range(len(all_bins))]
        sizes = [
            sum(bins[e, a][0] for a in allowed)
            for bins, allowed in zip(all_bins, bins_to_recover)
        ]
        best = min(range(len(sizes)), key=sizes.__getitem__)
        count, words = recover_words(
            n, best + 1, bins_to_recover[best], e, weights, p, modulus, sizes[best]
        )
        assert count == sizes[best]
        if words:
            assert len(set(words)) == len(words)
            print(
                f"{count} physical records backtracked at lag {best + 1}; {len(words)} verified, first {words[0]}"
            )
            if audit:
                native = audit_shells(
                    n, bound, weights, p, modulus, 2 * degree, all_bins
                )
                assert set(words) == native[e] and not any(native[1:e])
                print("Independent physical ball matched all lag/carry moments")
            return e
    return None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    assert run(8, 337, 191, 6, 11, 2, args.audit) == 6
    assert run(16, 1153, 194, 4, 97, 2, args.audit) == 4
