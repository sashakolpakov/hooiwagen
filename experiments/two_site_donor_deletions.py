"""Join two unequal occupied deletions using native LLL halves at three split sites."""

from collections import Counter, defaultdict
from itertools import combinations

from affine_reciprocal_deletions import grade_catalog, independent_shell, rotate
from flint import fmpz
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def quadratic_roots(a, b, c, p):
    a, b, c = a % p, b % p, c % p
    if not a:
        assert b or c
        return {(-c * pow(b, -1, p)) % p} if b else set()
    disc = (b * b - 4 * a * c) % p
    if pow(disc, (p - 1) // 2, p) == p - 1:
        return set()
    root = int(fmpz(disc).sqrtmod(p))
    inverse = pow(2 * a, -1, p)
    return {(-b + sign * root) * inverse % p for sign in (1, -1)}


def deletion_options(n, span):
    families = defaultdict(set)
    for start in range(2 * n):
        for gap in range(1, span + 1, 2):
            end = (start + gap) % (2 * n)
            if 0 in (start % n, end % n):
                continue
            even, odd = (start, end) if start % 2 == 0 else (end, start)
            families[even].add(odd)
    return families


def possible_keys(n, p, omega, target, rows, families):
    powers = [pow(omega, i, p) for i in range(2 * n)]
    odd = tuple(v if j % 2 else 0 for j, v in enumerate(rows[0]))
    b = omega * evaluate(odd, omega, p) % p
    d = powers[-1] * evaluate(odd, powers[-1], p) % p
    assert b
    alpha = d * pow(b, -1, p) % p
    panels = {name: defaultdict(list) for name in ("full", "rotation")}
    counts = Counter()
    for row_id, row in enumerate(rows):
        even = tuple(v if j % 2 == 0 else 0 for j, v in enumerate(row))
        a = omega * evaluate(even, omega, p) % p
        c = powers[-1] * evaluate(even, powers[-1], p) % p
        if not a or not c:
            counts["singular sources"] += 1
            continue
        beta = a * c * pow(b, -2, p) % p
        for even_site, odd_sites in families.items():
            e = powers[even_site]
            ebar = powers[-even_site]
            base = (target - e) % p
            for first, second in combinations(sorted(odd_sites), 2):
                x, y = powers[first], powers[second]
                factor = beta * x * y % p
                counts["quadratics"] += 1
                for o in quadratic_roots(
                    1 - factor,
                    -x - y + 2 * factor * base,
                    x * y - factor * base * base,
                    p,
                ):
                    counts["roots"] += 1
                    e_left = (base - o) % p
                    odd_left, odd_right = (o - x) % p, (o - y) % p
                    if not e_left or not odd_left or not odd_right:
                        continue
                    minus_site = (target - 2 * o) % p
                    reciprocal_site = (
                        ebar + alpha * e_left + o * powers[-(first + second) % (2 * n)]
                    ) % p
                    scale = e_left * pow(b, -1, p) % p
                    inverse = pow(a * scale % p, -1, p)
                    u, v = odd_left * inverse % p, odd_right * inverse % p
                    if not (b + a * u) % p or not (b + a * v) % p:
                        continue
                    key = (minus_site, reciprocal_site)
                    for site, phase in ((first, u), (second, v)):
                        at_native = (e + powers[site] + scale * (b + a * phase)) % p
                        at_minus = (e - powers[site] + scale * (b - a * phase)) % p
                        at_reciprocal = (
                            ebar + powers[-site] + scale * (d + c * pow(phase, -1, p))
                        ) % p
                        assert at_native == target and (at_minus, at_reciprocal) == key
                    record = (row_id, even_site, first, second, u, v)
                    panels["full"][key].append(record)
                    if pow(u, n, p) == 1 and pow(v, n, p) == 1:
                        panels["rotation"][key].append(record)
    return panels, counts


def physical_halves(n, p, omega, cap, offset):
    powers = [pow(omega, i, p) for i in range(offset, n, 2)]
    catalog = grade_catalog(powers, p, cap)
    by_residue = defaultdict(list)
    written = 0
    inverse_root = pow(omega, -1, p)
    for cost, table in enumerate(catalog):
        for residue, words in table.items():
            written += len(words)
            for w in words:
                if not offset and w[0]:
                    continue
                value = evaluate(w, inverse_root**2 % p, p) * inverse_root**offset % p
                by_residue[residue].append((cost, value, w))
    return by_residue, written


def complete_panel(keys, left, right, n, p, t, cap):
    counts = Counter()
    output = {}
    inverse_two = pow(2, -1, p)
    for (minus_site, reciprocal_site), records in keys.items():
        even = (t + minus_site) * inverse_two % p
        odd = (t - minus_site) * inverse_two % p
        for a, ubar, u in left.get(even, ()):
            for b, vbar, v in right.get(odd, ()):
                counts["joined half pairs"] += 1
                if a + b > cap or (ubar + vbar) % p != reciprocal_site:
                    continue
                counts["before deletions"] += 1
                residual = tuple(c for pair in zip(u, v) for c in pair)
                for rec in records:
                    _, e, first, second, _, _ = rec
                    if any(
                        residual[j % n] * (1 if j < n else -1) <= 0
                        for j in (e, first, second)
                    ):
                        continue
                    for other in (first, second):
                        digits = list(residual)
                        for j in (e, other):
                            digits[j % n] -= 1 if j < n else -1
                        if not any(digits[::2]) or not any(digits[1::2]):
                            break
                    else:
                        output[(1,) + residual[1:]] = (
                            (minus_site, reciprocal_site),
                            rec,
                        )
    return output, counts


def main():
    n, p, omega, cap = 16, 99713, 43978, 7
    target = p - 1
    assert pow(omega, n, p) == p - 1
    rows = reduce_rows(native_basis(n, p, omega), 0.99)
    print("LLL energies", list(map(energy, rows)))
    assert all(evaluate(row, omega, p) == 0 for row in rows)
    families = deletion_options(n, 5)
    panels, counts = possible_keys(n, p, omega, target, rows, families)
    print(
        "even slots",
        len(families),
        "allowed deletions",
        sum(map(len, families.values())),
        dict(counts),
    )
    left, left_count = physical_halves(n, p, omega, cap, 0)
    right, right_count = physical_halves(n, p, omega, cap, 1)
    print(
        "half records constructed",
        left_count,
        right_count,
        "after zero pin",
        sum(map(len, left.values())),
        sum(map(len, right.values())),
    )
    answers = []
    for name, keys in panels.items():
        output, physical_counts = complete_panel(keys, left, right, n, p, target, cap)
        print(
            name,
            "keys",
            len(keys),
            "occurrences",
            sum(map(len, keys.values())),
            dict(physical_counts),
            "outputs",
            output,
        )
        assert len(output) == 1 and all(evaluate(f, omega, p) == 0 for f in output)
        answers.append(next(iter(output)))
    assert answers[0] == answers[1]
    orbit = {rotate(answers[0], i) for i in range(2 * n)}
    shell = independent_shell(n, p, omega, cap + 1)
    assert all(not shell[e] for e in range(1, cap + 1)) and orbit == shell[cap + 1]


if __name__ == "__main__":
    main()
