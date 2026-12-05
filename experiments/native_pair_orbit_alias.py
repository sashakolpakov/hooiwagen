"""Replay two disjoint signed orbits with identical exact pair marginals."""

from collections import Counter
from itertools import combinations, count, product
from math import prod

from flint import fmpq_poly, fmpz, fmpz_poly
from folded_anchor_windows import energy, evaluate, reduce_rows


def orbit(word):
    result = set()
    for _ in range(2 * len(word)):
        result.add(word)
        word = (-word[-1], *word[:-1])
    return result


def galois(word, angle):
    result = [0] * len(word)
    for i, value in enumerate(word):
        wrap, index = divmod(angle * i, len(word))
        result[index] = -value if wrap % 2 else value
    return tuple(result)


def complete_small_shell(n, prime, root):
    checked = 0
    native = set()
    for grade in range(1, 5):
        for sites in combinations(range(n), grade):
            for signs in product((-1, 1), repeat=grade):
                word = [0] * n
                for i, sign in zip(sites, signs):
                    word[i] = sign
                checked += 1
                if not evaluate(word, root, prime):
                    native.add(tuple(word))
    for site, digit in product(range(n), (-2, 2)):
        word = [0] * n
        word[site] = digit
        checked += 1
        assert evaluate(word, root, prime)
    assert len(native) == 96 and {energy(word) for word in native} == {4}
    return native, checked


def lane_marginals(words, order, lanes):
    return {
        indices: Counter(tuple(word[j::lanes] for j in indices) for word in words)
        for indices in combinations(range(lanes), order)
    }


def interleave(local):
    return tuple(x for column in zip(*local) for x in column)


def multiply(left, right):
    n = len(left)
    cyclotomic = fmpz_poly([1] + [0] * (n - 1) + [1])
    remainder = fmpz_poly(list(left)) * fmpz_poly(list(right)) % cyclotomic
    return tuple(int(remainder[i]) for i in range(n))


def fourth_mark(word):
    square = multiply(word, word)
    return multiply(square, multiply(word, galois(word, -3)))


def marked_mean(words):
    marks = tuple(map(fourth_mark, words))
    assert len(set(marks)) == 1
    sums = tuple(map(sum, zip(*marks)))
    assert all(x % len(words) == 0 for x in sums)
    return tuple(x // len(words) for x in sums)


def projected_sum(tables, n, lanes, degree, phases, normalize=True):
    """Price an invariant field reading using only actual marked marginals."""
    coefficients = [0] * n
    size = sum(next(iter(tables.values())).values())
    for sites in product(range(n), repeat=len(degree)):
        groups = tuple(sorted({site % lanes for site in sites}))
        positions = [(groups.index(site % lanes), site // lanes) for site in sites]
        value = sum(
            multiplicity
            * prod(local[j][i] ** e for (j, i), e in zip(positions, degree))
            for local, multiplicity in tables[groups].items()
        )
        wrap, i = divmod(sum(site * phase for site, phase in zip(sites, phases)), n)
        coefficients[i] += -value if wrap % 2 else value
    if normalize:
        assert all(x % size == 0 for x in coefficients)
        return tuple(x // size for x in coefficients)
    return tuple(coefficients)


def combine_readings(h, first, second):
    n = len(h)
    assert any(first)
    numerator = multiply(multiply(h, h), galois(second, -1))
    denominator = fmpq_poly(list(galois(first, -1)))
    cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
    gcd, inverse, _ = denominator.xgcd(cyclotomic)
    assert gcd == 1
    quotient = fmpq_poly(list(numerator)) * inverse % cyclotomic
    assert all(quotient[i].q == 1 for i in range(n))
    return tuple(int(quotient[i].p) for i in range(n))


def mark_from_three_positions(tables, n, lanes):
    h = projected_sum(tables, n, lanes, (1, 1), (1, -1))
    first = projected_sum(tables, n, lanes, (1, 1, 2), (1, 1, -2))
    second = projected_sum(tables, n, lanes, (1, 1, 2), (3, -1, -2))
    return combine_readings(h, first, second)


def mark_from_pivot_pair_tables(tables, n, lanes):
    return combine_readings(
        projected_sum(tables, n, lanes, (1, 1), (1, -1)),
        projected_sum(tables, n, lanes, (1, 1), (1, 1), normalize=False),
        projected_sum(tables, n, lanes, (1, 1), (3, -1), normalize=False),
    )


def hensel_root(root, prime, precision, power, target):
    derivative_inverse = pow(power * pow(root, power - 1, prime), -1, prime)
    modulus = prime
    for _ in range(1, precision):
        next_modulus = modulus * prime
        error = (pow(root, power, next_modulus) - target) % next_modulus
        assert error % modulus == 0
        root += modulus * (-(error // modulus) * derivative_inverse % prime)
        modulus = next_modulus
    assert pow(root, power, modulus) == target % modulus
    return root


def decode_mark(mark, cap, prime, root):
    """Take only a priced field mark and recover all matching bounded native words."""
    n = len(mark)
    degree = 1
    while pow(-3, degree, 2 * n) != 1:
        degree += 1
    signed_power = 1 - (-3) ** degree
    power = abs(signed_power)
    sign = 1 if signed_power > 0 else -1
    assert any(mark)
    for aux in count(2 * n + 1, 2 * n):
        if not power % aux or not fmpz(aux).is_prime():
            continue
        roots = [r for r in range(1, aux) if pow(r, n, aux) == aux - 1]
        if all(evaluate(mark, r, aux) for r in roots):
            break
    precision, modulus = 1, aux
    threshold = (2 ** (n + 2) * (cap + 1)) ** n
    while modulus <= threshold:
        modulus *= aux
        precision += 1
    xi = hensel_root(roots[0], aux, precision, n, -1)
    powered_target = 1
    conjugate = mark
    for j in range(degree):
        scale = sign * (-3) ** (degree - 1 - j)
        value = evaluate(conjugate, xi, modulus)
        powered_target = powered_target * pow(value, scale, modulus) % modulus
        conjugate = galois(conjugate, -3)
    residues = [t for t in range(1, aux) if pow(t, power, aux) == powered_target % aux]
    candidates = set()
    for t in residues:
        lifted = hensel_root(t, aux, precision, power, powered_target)
        coefficients = [pow(xi, j, modulus) for j in range(n)] + [-lifted]
        rows = [[modulus] + [0] * n]
        for j in range(1, n + 1):
            rows.append(
                [-coefficients[j] % modulus] + [int(i == j) for i in range(1, n + 1)]
            )
        *numerator, denominator = reduce_rows(rows, 0.99)[0]
        if denominator == 0 or any(x % denominator for x in numerator):
            continue
        word = tuple(x // denominator for x in numerator)
        if (
            0 < energy(word) <= cap
            and not evaluate(word, root, prime)
            and fourth_mark(word) == mark
        ):
            candidates.add(word)
    return candidates, (aux, precision, len(residues))


def main():
    n, prime, root, lanes = 16, 641, 160, 4
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    native, checks = complete_small_shell(n, prime, root)
    target = {
        word
        for word in native
        if all(energy(word[j::lanes]) == 1 for j in range(lanes))
    }
    prototype = (-1, 0, 0, 0, 0, -1, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0)
    foreign = orbit(prototype)
    assert len(target) == len(foreign) == 32 and not target & foreign
    assert orbit(galois(prototype, -1)) == target
    assert evaluate(prototype, root, prime) == 174

    pairs = lane_marginals(target, 2, lanes)
    assert pairs == lane_marginals(foreign, 2, lanes)
    assert all(
        len(table) == 32 and set(table.values()) == {1} for table in pairs.values()
    )
    domains = [{word[j::lanes] for word in target} for j in range(lanes)]
    assert all(len(domain) == 8 for domain in domains)
    closure = {
        interleave(local)
        for local in product(*domains)
        if all((local[j], local[k]) in table for (j, k), table in pairs.items())
    }
    assert len(closure) == 96 and len({evaluate(x, root, prime) for x in closure}) == 65
    triples = lane_marginals(target, 3, lanes)
    assert {
        word
        for word in closure
        if all(
            tuple(word[j::lanes] for j in key) in table
            for key, table in triples.items()
        )
    } == target
    print(
        f"Grade audit {checks}. Pair closure {len(closure)} with {len(target)} native."
    )
    print(
        f"One full {len(foreign)}-word foreign orbit has identical pair multiplicities."
    )

    mark = mark_from_three_positions(
        lane_marginals(target, 1, lanes) | pairs | triples, n, lanes
    )
    other = mark_from_three_positions(
        lane_marginals(foreign, 1, lanes) | pairs | lane_marginals(foreign, 3, lanes),
        n,
        lanes,
    )
    assert mark == marked_mean(target) and other == marked_mean(foreign)
    assert mark != other
    for words, expected in ((target, mark), (foreign, other)):
        conditioned = {word for word in words if word[0]}
        assert len(conditioned) == 8 and all(abs(word[0]) == 1 for word in conditioned)
        conditioned_tables = lane_marginals(conditioned, 1, lanes) | lane_marginals(
            conditioned, 2, lanes
        )
        assert mark_from_pivot_pair_tables(conditioned_tables, n, lanes) == expected
    recovered, (aux, precision, attempts) = decode_mark(mark, 4, prime, root)
    assert recovered == target
    assert not decode_mark(other, 4, prime, root)[0]
    print(
        f"Three-position reads give one quartic mark: {attempts} roots mod {aux}, "
        f"lifted to {aux}^{precision}."
    )
    print("Pair moments conditioned on one fixed pivot give the same mark.")
    print(f"Recovered all {len(recovered)} native signs and rejected the alias mark.")


if __name__ == "__main__":
    main()
