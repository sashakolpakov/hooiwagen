"""A free-amplitude tree, its native derivative, and an exhaustive slope check."""

from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt


def evaluate(f, root, p):
    return sum(x * pow(root, j, p) for j, x in enumerate(f)) % p


def derivative(n, levels):
    h = [0] * n
    for j, v in enumerate(levels):
        z = (j + v) % (2 * n)
        h[z % n] += 1 if z < n else -1
    return tuple(h)


def majority(values):
    counts = Counter(values)
    return next((v for v, count in counts.items() if count > len(values) // 2), None)


def exhaustive():
    n, b, L, D = 4, 4, 3, 1
    P = 2 * n
    checked = Counter()
    for a0, a1, k1, a2, k2 in product(range(P), repeat=5):
        a = (a0, a1, a2)
        lines = [(a0 * j % P, (k1 + a1 * j) % P, (k2 + a2 * j) % P) for j in range(b)]
        law = [majority(v) for v in lines]
        if None in law:
            continue
        hitsets = [[j for j in range(b) if lines[j][i] == law[j]] for i in range(L)]
        hashes = [(j + l) % b for j, l in enumerate(law)]
        if all(x % 2 == 0 for x in a):
            checked["even"] += 1
            assert len(set(hashes)) == b
        elif not any(
            (i - j) % D == 0
            for k in range(L)
            if a[k] % 2
            for i, j in combinations(hitsets[k], 2)
        ):
            checked["mixed-without-odd-seed"] += 1
            assert b > L * D and max(Counter(hashes).values()) <= D
            assert any(derivative(n, law))
    assert len(checked) == 2
    print(
        "All fully covered degree-four slope patterns with first phase normalized:",
        dict(checked),
    )


def controls(n, p, omega, bs, exps, tables, subset):
    # c_i=omega^k_i T+b_i. The first occurrence in the subset names T.
    root = subset[0]
    for order in permutations(subset[1:]):

        def extend(k, pars, order=order):
            if k == len(order):
                yield tuple((i, *pars[i]) for i in sorted(pars))
                return
            i = order[k]
            for parent, (level, offset) in pars.items():
                for j in range(bs):
                    power = pow(omega, exps[i] * j, p)
                    ratio = (exps[parent] - exps[i]) * j
                    add = (tables[parent][j] - tables[i][j]) * pow(power, -1, p)
                    new = (
                        (level + ratio) % (2 * n),
                        (add + offset * pow(omega, ratio, p)) % p,
                    )
                    yield from extend(k + 1, pars | {i: new})

        yield from extend(0, {root: (0, 0)})


def native_regression():
    # The prime and modes were selected to make the native derivative nonzero
    # as a word and zero at the specified root. The tables are planted.
    n, b, m, p, omega, cap = 16, 8, 2, 2113, 2005, 8
    a, kappa = (6, 14, 22), (0, 0, 16)
    levels = [
        majority(tuple((e * j + k) % (2 * n) for e, k in zip(a, kappa)))
        for j in range(b)
    ]
    assert None not in levels
    planted = derivative(n, levels)
    assert evaluate(planted, omega, p) == 0 and sum(x * x for x in planted) == b
    root = pow(omega, b, p)
    seed = 47
    intercept = tuple(
        (evaluate(planted[j::b], root, p) - seed * pow(omega, l, p)) % p
        for j, l in enumerate(levels)
    )
    tables = [intercept] * 3
    bound = isqrt(cap)
    small = [
        z
        for z in product(range(-bound, bound + 1), repeat=m)
        if sum(t * t for t in z) <= cap
    ]
    lookup = {evaluate(z, root, p): z for z in small}
    assert len(lookup) == len(small)
    exports = set()
    direct = set()

    def finish(pars, t):
        lanes = []
        for j in range(b):
            vals = [
                (
                    tables[i][j]
                    + pow(omega, a[i] * j, p) * (pow(omega, k, p) * t + offset)
                )
                % p
                for i, k, offset in pars
            ]
            reading = majority(vals)
            if reading not in lookup:
                return
            lanes.append(lookup[reading])
        w = tuple(lanes[j][h] for h in range(m) for j in range(b))
        if any(w) and sum(v * v for v in w) <= cap and not evaluate(w, omega, p):
            direct.add(w)

    tried = set()
    for subset in (*combinations(range(3), 2), tuple(range(3))):
        for pars in controls(n, p, omega, b, a, tables, subset):
            if pars in tried:
                continue
            tried.add(pars)
            laws = []
            finite = set()
            for j in range(b):
                pairs = [
                    (
                        (a[i] * j + k) % (2 * n),
                        (tables[i][j] + pow(omega, a[i] * j, p) * offset) % p,
                    )
                    for i, k, offset in pars
                ]
                for (s, t), (r, u) in combinations(pairs, 2):
                    if s != r:
                        den = (pow(omega, s, p) - pow(omega, r, p)) % p
                        finite.add((u - t) * pow(den, -1, p) % p)
                laws.append(majority(pairs))
            if None not in laws:
                ls, offset = zip(*laws)
                h = derivative(n, ls)
                weight = evaluate(h, omega, p)
                if weight:
                    finite.add(-evaluate(offset, omega, p) * pow(weight, -1, p) % p)
                else:
                    if any(h) and sum(v * v for v in h) <= cap:
                        exports.add(h)
                finite.update((-s * pow(omega, -k, p)) % p for k, s in laws)
            for t in finite:
                finish(pars, t)
    assert planted in exports and planted not in direct
    print(
        f"n={n}, p={p}: {len(tried)} relative tree settings, {len(direct)} direct words and "
        f"{len(exports)} distinct native derivatives. The derivative returns the planted grade-{cap} word."
    )


if __name__ == "__main__":
    exhaustive()
    native_regression()
