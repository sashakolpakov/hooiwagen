"""Recover an occupied native slice from approximate single-mark histograms."""

from collections import Counter
from math import comb

from flint import arb, ctx, fmpz_mod_poly_ctx, nmod_mat
from foreign_pair_field_line import CAP, N, P, ball, residue

MARK_PRIME = 131


def filter_weights():
    # For this finite check 2*3*5*7*11>P, so one geometric sum
    # is at most 1/sqrt(2) at each nonzero residue.
    ctx.prec = 100
    weights = [arb(1)]
    for a in range(1, P):
        weight = arb(1)
        for modulus in (2, 3, 5, 7, 11):
            centered = a * pow(modulus, -1, P) % P
            angle = arb.pi() * centered / P
            quotient = (modulus * angle).sin() / (modulus * angle.sin())
            weight *= quotient**24
        assert weight < arb(1) / 4095
        weights.append(weight)
    return weights


def interpolate(lists, coefficient_count=N, mark_prime=MARK_PRIME):
    field = fmpz_mod_poly_ctx(mark_prime)
    list_size = max(map(len, lists.values()))
    weighted_degree = len(lists) - 1
    y_degree = 2 * list_size
    terms = [
        (i, j)
        for j in range(y_degree + 1)
        for i in range(weighted_degree - (coefficient_count - 1) * j + 1)
    ]
    rows = []
    for t, keys in lists.items():
        for key in keys:
            rows.append(
                [
                    pow(t, i, mark_prime) * pow(key, j, mark_prime) % mark_prime
                    for i, j in terms
                ]
            )
    assert len(terms) > len(rows)
    vectors, dimension = nmod_mat(rows, mark_prime).nullspace()
    assert dimension > 0
    columns = [
        [0] * (weighted_degree + 1 - (coefficient_count - 1) * j)
        for j in range(y_degree + 1)
    ]
    for row, (i, j) in enumerate(terms):
        columns[j][i] = int(vectors[row, 0])
    return field, [field(col) for col in columns], len(rows), len(terms)


def series_roots(field, polynomial, coefficient_count=N, mark_prime=MARK_PRIME):
    zero = field([])
    one = field([1])

    def remove_x_content(columns):
        order = min(
            i
            for col in columns
            if col
            for i, coefficient in enumerate(col.coeffs())
            if coefficient
        )
        return [col.right_shift(order) for col in columns]

    level = [((), remove_x_content(polynomial))]
    widths = []
    for _ in range(coefficient_count):
        next_level = []
        for prefix, columns in level:
            initial = field([col.constant_coefficient() for col in columns])
            assert initial
            for a, _ in initial.roots():
                child = [field([]) for _ in columns]
                for j, col in enumerate(columns):
                    for i in range(j + 1):
                        child[i] += (
                            col * (comb(j, i) * pow(int(a), j - i))
                        ).left_shift(i)
                next_level.append(((*prefix, int(a)), remove_x_content(child)))
        level = next_level
        widths.append(len(level))
    roots = []
    for coefficients, _ in level:
        candidate = field(list(coefficients))
        value = zero
        power = one
        for col in polynomial:
            value += col * power
            power *= candidate
        if not value:
            roots.append(
                tuple(
                    (c + mark_prime // 2) % mark_prime - mark_prime // 2
                    for c in coefficients
                )
            )
    return roots, widths


def main():
    weights = filter_weights()
    # A fixed two-digit slice of the previously studied p881 fixture.
    catalogue = [
        (word, weights[residue(word)])
        for energy, word in ball(CAP)
        if energy == CAP and word[:2] == (-1, 1)
    ]
    total = sum(weight for _, weight in catalogue)
    lists = {}
    for t in range(MARK_PRIME):
        masses = [arb(0) for _ in range(MARK_PRIME)]
        powers = [pow(t, j, MARK_PRIME) for j in range(N)]
        for word, weight in catalogue:
            value = sum(x * power for x, power in zip(word, powers)) % MARK_PRIME
            masses[value] += weight
        # Threshold is tau/2, with tau=1/4. Enclosures certify each decision.
        lists[t] = []
        for b, mass in enumerate(masses):
            gap = 8 * mass - total
            if gap > 0:
                lists[t].append(b)
            else:
                assert gap < 0

    field, polynomial, constraints, columns = interpolate(lists)
    roots, widths = series_roots(field, polynomial)
    found = {
        word
        for word in roots
        if word[:2] == (-1, 1) and sum(x * x for x in word) == CAP and not residue(word)
    }
    # Independent original shell verification, after the marked decoder.
    entire = {x for e, x in ball(CAP) if e and not residue(x)}
    expected = {x for x in entire if x[:2] == (-1, 1)}
    mode = tuple(
        Counter(column).most_common(1)[0][0] for column in zip(*sorted(expected))
    )
    assert all(sum(x * x for x in word) == CAP for word in entire)
    assert (
        len(entire) == 16
        and found == expected
        and len(expected) == 4
        and mode not in entire
    )
    assert len(catalogue) == 312 and (constraints, columns) == (512, 927)
    print(
        f"{len(catalogue)} physical paths, {len(entire)} original minima, {len(found)} recovered"
    )
    print(
        f"{MARK_PRIME} scalar marks, {constraints} listed values, {columns} interpolant columns"
    )
    print(f"Root-tree widths {widths}; single-site modes are not an original minimum.")


if __name__ == "__main__":
    main()
