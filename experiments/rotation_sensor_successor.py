"""Blindly price sparse readings and signed cyclic differences at a split prime.

The input supplies n, p, the root, the energy cap and the sensor modulus.
The two sensors are the first eligible systematic row and the reciprocal of
the first eligible LLL row. Every constant template is priced simultaneously.
The control enumerates the physical ball only after both searches finish.
The fixture and cap were known, and its reading statistics informed the
choice of the two row policies during development.
Requires python-flint.
"""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from math import isqrt

from flint import fmpz_mat

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from odd_phase_digit_windows import combine, monomial, multiply


def residues(word, modulus):
    return tuple(x % modulus for x in word)


def reciprocal(word, modulus):
    """Return c and theta with c a power of two and theta * word = c mod M."""
    n = len(word)
    matrix = fmpz_mat([multiply(word, monomial(n, j)) for j in range(n)])
    first_row = matrix.inv().tolist()[0]
    denominators = [int(x.denominator) for x in first_row]
    powers = [d & -d for d in denominators]
    scale = max(powers)
    theta = tuple(int(x.numerator) * (scale // power)
                  * pow(d // power, -1, modulus) % modulus
                  for x, d, power in zip(first_row, denominators, powers))
    assert residues(multiply(word, theta), modulus) == (scale % modulus,) + (0,) * (n - 1)
    return scale, theta


def coordinate_pivots(rows, modulus):
    """Triangularize the row subgroup using pivots on physical coordinates."""
    rows = list(rows)
    pivots = []
    while rows:
        choices = ((x & -x, i, j) for i, row in enumerate(rows)
                   for j, x in enumerate(row) if x)
        choice = min(choices, default=None)
        if choice is None:
            break
        power, i, j = choice
        row = rows.pop(i)
        inv = pow(row[j] // power, -1, modulus)
        row = residues((x * inv for x in row), modulus)
        # All entries have this factor. Thus the whole pivot row has the
        # same additive order as its j-th entry, including nonunit pivots.
        pivots.append((j, power, row))
        rows = [residues((x - (other[j] // power) * y
                          for x, y in zip(other, row)), modulus) for other in rows]
    return pivots


@dataclass
class Window:
    name: str
    lag: int
    sensor: tuple
    scale: int
    constant: tuple
    impulses: tuple


def windows(name, anchor, modulus, cap):
    n = len(anchor)
    for lag in range(2 * n):
        # lag 0 denotes the raw reading. lag n gives twice the reading.
        sensor = (anchor if lag == 0 else
                  combine((1, anchor), (-1, multiply(anchor, monomial(n, lag)))))
        scale, theta = reciprocal(sensor, modulus)
        if modulus // scale <= 2 * isqrt(cap):
            raise ValueError("modulus too small for unique centered physical digits")
        impulses = tuple(residues(multiply(theta, monomial(n, j)), modulus)
                         for j in range(n))
        constant = residues(multiply(theta, (1,) * n), modulus)
        yield Window(name, lag, sensor, scale, constant, impulses)


def price(window, exceptions, modulus, cap, p, omega, stats):
    n = len(window.sensor)
    rows = [window.constant] + [window.impulses[j] for j in exceptions]
    pivots = coordinate_pivots(rows, modulus)
    stats["supports"] += 1
    stats["max_pivots"] = max(stats["max_pivots"], len(pivots))
    physical_modulus = modulus // window.scale
    good = tuple(j for j in range(n) if j not in exceptions)
    assert good

    def lift(depth, partial, remaining):
        if depth < len(pivots):
            j, power, row = pivots[depth]
            bound = isqrt(remaining)
            for digit in range(-bound, bound + 1):
                stats["pivot_trials"] += 1
                delta = (window.scale * digit - partial[j]) % modulus
                if delta % power == 0:
                    multiple = delta // power
                    child = residues((x + multiple * y for x, y in zip(partial, row)),
                                     modulus)
                    yield from lift(depth + 1, child, remaining - digit * digit)
            return
        stats["terminal_residues"] += 1
        if any(x % window.scale for x in partial):
            return
        f = tuple((x // window.scale + physical_modulus // 2) % physical_modulus
                  - physical_modulus // 2 for x in partial)
        if not 0 < energy(f) <= cap:
            return
        stats["native_tests"] += 1
        if evaluate(f, omega, p):
            return
        reading = residues(multiply(window.sensor, f), modulus)
        level = reading[good[0]]
        if all(reading[j] == level for j in good):
            yield window.name, window.lag, f, level

    return lift(0, (0,) * n, cap)


def search(family, modulus, cap, p, omega, max_errors):
    stats = Counter()
    n = len(family[0].sensor)
    for k in range(max_errors + 1):
        hits = set()
        for window in family:
            for exceptions in combinations(range(n), k):
                hits.update(price(window, exceptions, modulus, cap, p, omega, stats))
        if hits:
            return k, hits, dict(stats)
    raise AssertionError("fixture has no recovered word at this cutoff")


def reference_hits(family, words, modulus, k):
    hits = set()
    for window in family:
        for f in words:
            counts = Counter(residues(multiply(window.sensor, f), modulus))
            hits.update((window.name, window.lag, f, level) for level, count in counts.items()
                        if len(f) - count <= k)
    return hits


def main():
    n, p, omega, cap, modulus = 8, 337, 191, 6, 32
    assert pow(omega, n, p) == p - 1
    basis = native_basis(n, p, omega)
    reduced = reduce_rows(basis, .99)

    def eligible(rows):
        return next((i, tuple(row)) for i, row in enumerate(rows)
                    if energy(row) > cap and sum(x % modulus != 0 for x in row) > 1
                    and any(x % 2 for x in row))

    i, systematic = eligible(basis)
    j, reduced_row = eligible(reduced)
    _, inverse = reciprocal(reduced_row, modulus)
    assert evaluate(systematic, omega, p) == evaluate(reduced_row, omega, p) == 0
    named = [(f"systematic[{i}]", systematic), (f"reciprocal(LLL[{j}])", inverse)]
    family = [w for name, anchor in named for w in windows(name, anchor, modulus, cap)]
    identity = list(windows("identity", monomial(n, 0), modulus, cap))
    k, hits, stats = search(family, modulus, cap, p, omega, 3)
    ki, control, identity_stats = search(identity, modulus, cap, p, omega, 3)
    print(f"n={n} p={p} omega={omega} B={cap} M={modulus}; "
          f"source energies {energy(systematic)}, {energy(reduced_row)}")
    print(f"{len(family)} windows; first hit k={k}; {stats}")
    print(f"{len(identity)} identity windows; first hit k={ki}; {identity_stats}")
    for name, _ in named:
        matches = sorted(h for h in hits if h[0] == name)
        print(f"{name}: {len(matches)} (lag,word,level) hits; first={matches[0][1:]}")
    print(f"{len({f for _, _, f, _ in hits})} distinct recovered native words")

    # Independent postcheck. No word from this enumeration chose the sensors,
    # exception sets, pivots, levels or outputs above.
    bound = isqrt(cap)
    pool = [f for f in product(range(-bound, bound + 1), repeat=n)
            if 0 < energy(f) <= cap and evaluate(f, omega, p) == 0]
    assert k == 2 and ki == 3 and len(pool) == 16 and min(map(energy, pool)) == cap
    assert hits == reference_hits(family, pool, modulus, k)
    assert control == reference_hits(identity, pool, modulus, ki)
    assert not reference_hits(family, pool, modulus, k - 1)
    assert not reference_hits(identity, pool, modulus, ki - 1)
    assert any(lag and level and name == named[0][0] for name, lag, _, level in hits)
    assert any(lag == level == 0 and name == named[1][0] for name, lag, _, level in hits)
    print(f"PASS postcheck: {(2 * bound + 1) ** n} physical tuples; "
          f"{len(pool)} minima of energy {cap}; best ordinary LLL row {min(map(energy, reduced))}")


if __name__ == "__main__":
    main()
