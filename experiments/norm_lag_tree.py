"""Read sibling/parent lag triples on a physical shell, then price their tree."""

import argparse
from functools import cache
from itertools import product
from math import comb, isqrt

from capped_norm_lags import atom_cap, centered_weights
from flint import fmpq, fmpq_mat


def lag_order_and_edges(n, step, lags):
    m = n // 2
    unseen = set(range(m))
    order = []
    while unseen:
        v = min(unseen)
        while v in unseen:
            unseen.remove(v)
            order.extend((v, v + m))
            v = (v + step) % m
    place = {v: i for i, v in enumerate(order)}
    closing = [[] for _ in order]
    last = list(range(n))
    for k, lag in enumerate(lags):
        for v in range(n):
            a, b = sorted((place[v], place[(v + lag) % n]))
            closing[b].append((a, k, 1 if v + lag < n else -1))
            last[a] = max(last[a], b)
    return order, closing, last


def transition_moments(old, shift):
    return [
        sum(comb(j, k) * shift ** (j - k) * old[k] for k in range(j + 1))
        for j in range(len(old))
    ]


def increment(table, key, values):
    if key in table:
        acc = table[key]
        for k, v in enumerate(values):
            acc[k] += v
    else:
        table[key] = values


def lag_moments(n, weights, p, step, lags, energy, modulus, degree):
    order, closing, last = lag_order_and_edges(n, step, lags)
    active = []
    table = {(0, (0,) * len(lags), 0, ()): [1] + [0] * (2 * degree)}
    for i, v in enumerate(order):
        shifts = {
            j: [
                comb(k, h) * (j * weights[v]) ** (k - h)
                for k in range(2 * degree + 1)
                for h in range(k + 1)
            ]
            for j in range(-isqrt(energy), isqrt(energy) + 1)
        }
        addr = {a: k for k, a in enumerate(active)}
        edges = [(addr[a], k, s) for a, k, s in closing[i]]
        new_active = [a for a in active + [i] if last[a] > i]
        keep = [addr[a] if a != i else len(active) for a in new_active]
        new = {}
        for (e, corr, r, digits), old in table.items():
            cap = isqrt(energy - e)
            for y in range(-cap, cap + 1):
                z = list(corr)
                for a, k, s in edges:
                    z[k] += s * digits[a] * y
                full = digits + (y,)
                dest = (
                    e + y * y,
                    tuple(z),
                    (r + weights[v] * y) % modulus,
                    tuple(full[t] for t in keep),
                )
                coefs = shifts[y]
                vals = [
                    sum(coefs[k * (k + 1) // 2 + j] * old[j] for j in range(k + 1))
                    for k in range(2 * degree + 1)
                ]
                increment(new, dest, vals)
        active, table = new_active, new
    cap = isqrt(energy * sum(a * a for a in weights)) // p
    inverse = pow(p, -1, modulus)
    assert modulus > 2 * cap
    buckets = {}
    for (e, corr, r, _), old in table.items():
        if e != energy:
            continue
        t = (r * inverse + modulus // 2) % modulus - modulus // 2
        if abs(t) > cap:
            continue
        vals = transition_moments(old, -p * t)
        assert all(v % modulus**i == 0 for i, v in enumerate(vals))
        increment(buckets, corr, [v // modulus**i for i, v in enumerate(vals)])
    return buckets


def tree_factors(n):
    for j in range(1, n // 4 + 1):
        yield 2 * j, ((j, n // 2 - j, 2 * j) if 2 * j < n // 2 else (j,))


def direct_physical_moments(n, weights, p, e, M, k):
    factors = list(tree_factors(n))
    measured = {node: {} for node, _ in factors}
    cap = isqrt(e * sum(a * a for a in weights)) // p
    inv = pow(p, -1, M)

    def search(word, rest):
        if len(word) < n:
            r = isqrt(rest)
            for digit in range(-r, r + 1):
                search(word + [digit], rest - digit * digit)
            return
        if rest:
            return
        S = sum(q * v for q, v in zip(weights, word))
        t = (S * inv + M // 2) % M - M // 2
        if abs(t) > cap:
            return
        extended = word + [-v for v in word]
        lags = [
            sum(v * extended[i + j] for i, v in enumerate(word)) for j in range(n // 2)
        ]
        D = (S - p * t) // M
        for node, indices in factors:
            increment(
                measured[node],
                tuple(lags[j] for j in indices),
                [D**a for a in range(2 * k + 1)],
            )

    search([], e)
    return measured


def tables_for(n, p, omega, e, M, k, audit=False):
    weights = centered_weights(n, p, omega)
    direct = direct_physical_moments(n, weights, p, e, M, k) if audit else None
    cats = {}
    for node, lags in tree_factors(n):
        bins = lag_moments(n, weights, p, node // 2, lags, e, M, k)
        if direct is not None:
            assert bins == direct[node]
        cats[node] = {
            row for row, moments in bins.items() if atom_cap(moments, k) >= 2 * n
        }
    return cats


def direct_tree_moments(n, p, omega, e, cats, order, L):
    factors = list(tree_factors(n))
    domains = [set(range(-e, e + 1)) for _ in range(n // 2)]
    for node, indices in factors:
        for i, j in enumerate(indices):
            domains[j] &= {row[i] for row in cats[node]}
    weights = [
        (pow(omega, j, p) + pow(omega, -j, p) + p // 2) % p - p // 2
        for j in range(1, n // 2)
    ]
    cap = (e + sum(abs(w) * e for w in weights)) // p
    inv = pow(p, -1, L)
    count = 0
    moments = [0] * (order + 1)
    for row in product(*domains[1:]):
        if any(
            tuple(row[j - 1] for j in indices) not in cats[node]
            for node, indices in factors
        ):
            continue
        count += 1
        raw = e + sum(s * a for s, a in zip(weights, row))
        t = (raw * inv + L // 2) % L - L // 2
        if abs(t) <= cap:
            D = (raw - p * t) // L
            moments = [v + D**j for j, v in enumerate(moments)]
    return count, moments


def root_moments(n, p, omega, e, cats, order, modulus, pins):
    """Sum raw residue-score powers over the glued tree and return carry moments."""
    scalars = [
        (pow(omega, i, p) + pow(omega, -i, p) + p // 2) % p - p // 2
        for i in range(n // 2)
    ]
    bound = (e + sum(abs(w) * e for w in scalars[1:])) // p
    assert modulus > 2 * bound
    choose = [[comb(i, j) for j in range(i + 1)] for i in range(order + 1)]
    units = [1] + [0] * order

    @cache
    def visit(node, value):
        if node in pins and pins[node] != value:
            return {}
        contribution = scalars[node] * value if node < n // 2 else e
        if node % 2:
            return {contribution % modulus: [contribution**j for j in range(order + 1)]}
        child = node // 2
        result = {}
        for row in cats[node]:
            if node == n // 2:
                left = visit(child, row[0])
                right = {0: units}
            else:
                a, b, c = row
                if value != c:
                    continue
                left = visit(child, a)
                right = visit(n // 2 - child, b)
            for l, ml in left.items():
                for r, mr in right.items():
                    moments = [
                        sum(choose[j][i] * ml[i] * mr[j - i] for i in range(j + 1))
                        for j in range(order + 1)
                    ]
                    increment(
                        result,
                        (l + r + contribution) % modulus,
                        transition_moments(moments, contribution),
                    )
        return result

    table = visit(n // 2, 0)
    raw_count = sum(v[0] for v in table.values())
    out = [0] * (order + 1)
    for r, raw in table.items():
        t = (r * pow(p, -1, modulus) + modulus // 2) % modulus - modulus // 2
        if abs(t) > bound:
            continue
        shifted = transition_moments(raw, -p * t)
        assert all(v % modulus**i == 0 for i, v in enumerate(shifted))
        for i, v in enumerate(shifted):
            out[i] += v // modulus**i
    return raw_count, out


def zero_indicator(moments):
    if not moments[0]:
        return [fmpq(0)]
    for d in range(1, (len(moments) - 1) // 2 + 1):
        gram = fmpq_mat([[moments[i + j] for j in range(d)] for i in range(d)])
        top = fmpq_mat([[moments[i + d]] for i in range(d)])
        coefficients = gram.solve(top)
        if (top.transpose() * coefficients)[0, 0] != moments[2 * d]:
            continue
        annihilator = [-coefficients[j, 0] for j in range(d)] + [fmpq(1)]
        if annihilator[0]:
            return [fmpq(0)]
        assert annihilator[1]
        return [z / annihilator[1] for z in annihilator[1:]]
    return None


def price_grade(
    n, p, omega, e, M, k, root_modulus, root_degree, profile_limit, audit=False
):
    cats = tables_for(n, p, omega, e, M, k, audit)
    total, moments = root_moments(
        n, p, omega, e, cats, 2 * root_degree, root_modulus, {}
    )
    if audit:
        assert (total, moments) == direct_tree_moments(
            n, p, omega, e, cats, 2 * root_degree, root_modulus
        )
    selector = zero_indicator(moments)
    if selector is None:
        raise ValueError(f"discrepancy support unresolved through degree {root_degree}")

    def apply(data):
        answer = sum(a * b for a, b in zip(data, selector))
        assert answer.denominator == 1 and answer >= 0
        return int(answer)

    hits = apply(moments)
    if hits > profile_limit:
        raise ValueError(f"need to lift {hits} norm candidates")
    answers = []

    def branch(pins, count):
        if not count:
            return
        if len(pins) == n // 2 - 1:
            assert count == 1
            answers.append(tuple(pins[j] for j in range(1, n // 2)))
            return
        j = len(pins) + 1
        for value in range(-e, e + 1):
            fixed = pins | {j: value}
            _, v = root_moments(
                n, p, omega, e, cats, len(selector) - 1, root_modulus, fixed
            )
            branch(fixed, apply(v))

    branch({}, hits)
    assert len(answers) == hits
    print(
        f"n={n} grade={e}: {total} tree assignments, {moments[0]} after small modulus, "
        f"degree-{len(selector) - 1} selector, {hits} native norm candidates"
    )
    return answers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    for n, p, omega, bound, M in [(8, 337, 191, 6, 11), (16, 1153, 194, 4, 97)]:
        for e in range(1, bound + 1):
            answers = price_grade(n, p, omega, e, M, 2, 197, 12, 5, args.audit)
            if e < bound:
                assert not answers
            else:
                assert answers == (
                    [(-2, 0, 1)] if n == 8 else [(1, 0, -1, -1, -1, -1, -1)]
                )
                from gaussian_band_norm import lift, profile_from_lags

                h = profile_from_lags(n, e, answers[0])
                assert lift(h, p, omega, n // 4) is not None


if __name__ == "__main__":
    main()
