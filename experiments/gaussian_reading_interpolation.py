"""List native words meeting a weighted table of Gaussian polynomial readings.

The degree-eight regression synthesizes the noisy table from a known word.
The search sees that table, the cap and the original prime. It learns the
search polynomial without knowing which entries are correct.
"""

from math import comb

from gaussian_residue_list import ResidueList, energy, evaluate, physical_shell


def null_vector(rows, width, prime):
    """Find a nonzero null vector over a possibly large prime field."""
    rows = [[int(a) % prime for a in row] for row in rows]
    pivots = []
    for col in range(width):
        start = len(pivots)
        idx = next((i for i in range(start, len(rows)) if rows[i][col]), None)
        if idx is None:
            continue
        rows[start], rows[idx] = rows[idx], rows[start]
        inv = pow(rows[start][col], -1, prime)
        pivot = [(inv * a) % prime for a in rows[start]]
        rows[start] = pivot
        for i in range(start + 1, len(rows)):
            mult = rows[i][col]
            if mult:
                rows[i] = [(a - mult * c) % prime for a, c in zip(rows[i], pivot)]
        pivots.append(col)
    free = next((j for j in range(width) if j not in pivots), None)
    if free is None:
        raise ValueError("The table leaves no nonzero interpolation polynomial")
    vector = [0] * width
    vector[free] = 1
    for j, row in reversed(list(zip(pivots, rows))):
        vector[j] = -sum(a * x for a, x in zip(row[j + 1 :], vector[j + 1 :])) % prime
    return vector


def learn_polynomial(decoder, table, limit):
    base = decoder.base
    t = base.gen()
    terms = [
        (a, h)
        for h in range(limit // decoder.b + 1)
        for a in range(limit - decoder.b * h + 1)
    ]
    rows = []
    previous = base.one()
    for modulus, readings in table:
        if modulus.degree() < 1 or modulus.gcd(previous).degree() != 0:
            raise ValueError("The reading positions must be pairwise coprime")
        previous *= modulus
        for residue, mult in readings:
            for j in range(mult):
                divisor = modulus ** (mult - j)
                columns = [
                    (t**a * comb(h, j) * residue ** (h - j)) % divisor
                    if h >= j
                    else base.zero()
                    for a, h in terms
                ]
                rows.extend(
                    [int(poly[k]) for poly in columns] for k in range(divisor.degree())
                )
    if len(rows) >= len(terms):
        raise ValueError("The sufficient dimension inequality fails")
    coeffs = null_vector(rows, len(terms), decoder.ell)
    first_y = min(h for (_, h), v in zip(terms, coeffs) if v)
    result = sum(
        (v * t**a for (a, h), v in zip(terms, coeffs) if h == first_y), base.zero()
    )
    return result, len(terms), len(rows)


def score(poly, table):
    return sum(
        modulus.degree() * mult
        for modulus, readings in table
        for residue, mult in readings
        if (poly - residue) % modulus == 0
    )


def search(decoder, table, limit, grade, p, omega):
    result, variables, equations = learn_polynomial(decoder, table, limit)
    digits = decoder.gaussian_digits(grade)
    words = set()
    for root in decoder.residue_candidates(tuple(map(int, result))):
        if all(v in digits for v in root):
            pairs = [digits[v] for v in root]
            f = tuple(a for a, _ in pairs) + tuple(b for _, b in pairs)
            if energy(f) == grade and evaluate(f, omega, p) == 0:
                poly = decoder.base(list(decoder.local_polynomial(f)))
                if score(poly, table) > limit:
                    words.add(f)
    return words, result, variables, equations


def main():
    decoder = ResidueList(8, 13)
    t = decoder.base.gen()
    source = (-1, -1, 0, 0, -1, 0, 0, 0)
    poly = decoder.base(list(decoder.local_polynomial(source)))
    first = t * (t - 1)
    table = [(first, [(poly % first, 2)])]
    for j in range(2, 7):
        modulus = t - j
        readings = [(poly % modulus, 1)]
        if j == 3:
            readings.append(((poly + 1) % modulus, 1))
        table.append((modulus, readings))
    table.append((t - 7, [((poly + 1) % (t - 7), 1)]))
    words, result, variables, equations = search(decoder, table, 8, 3, 17, 3)
    truth = {
        f
        for f in physical_shell(8, 3)
        if evaluate(f, 3, 17) == 0
        and score(decoder.base(list(decoder.local_polynomial(f))), table) > 8
    }
    assert words == truth and source in words
    print("unknowns, equations, learned degree, admitted native words")
    print(variables, equations, result.degree(), len(words))


if __name__ == "__main__":
    main()
