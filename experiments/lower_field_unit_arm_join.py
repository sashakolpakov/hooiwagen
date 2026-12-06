"""Join native conductor halves after multiplicative corrections in the lower field."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import comb, gcd

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_relative_mode_agreement import first_shell_audit


def shift(word, exponent):
    degree = len(word)
    answer = [0] * degree
    for i, coefficient in enumerate(word):
        position = (i + exponent) % (2 * degree)
        answer[position % degree] = coefficient if position < degree else -coefficient
    return tuple(answer)


def add_shifts(word, shifts):
    result = [0] * len(word)
    for exponent in shifts:
        for i, x in enumerate(shift(word, exponent)):
            result[i] += x
    return tuple(result)


def unit_actions(m, j):
    # u=1+Y^j+Y^(-j). The geometric sum inverts (1-Y^(3j))/(1-Y^j).
    order = 2 * m // gcd(j, 2 * m)
    length = pow(3, -1, order)
    inverse = [(1 + 3 * i) * j for i in range(length)]
    # Combine equal signed shifts before applying the action repeatedly.
    weights = Counter()
    for exponent in inverse:
        position = exponent % (2 * m)
        weights[position % m] += 1 if position < m else -1
    assert all(abs(value) <= 1 for value in weights.values())
    inverse = [i if value == 1 else i + m for i, value in weights.items() if value]
    return (0, j, -j), inverse


def unit_orbit(word, actions, cap, all_powers):
    """Visit exactly the affordable powers; convexity certifies the two tail stops."""
    if energy(word) < cap:
        yield (0, 0), word
    for j, (direct, inverse) in actions.items():
        for step, shifts in ((1, direct), (-1, inverse)):
            previous = energy(word)
            current = word
            power = 0
            while True:
                power += step
                current = add_shifts(current, shifts)
                value = energy(current)
                if value < cap:
                    yield (j, power), current
                if not all_powers or (value >= cap and value >= previous):
                    break
                previous = value


@dataclass(frozen=True)
class Arm:
    word: tuple
    unit: tuple
    residue: int
    cost: int


def long_shared_register(pairs, m, p, omega, cap, width=64):
    """Price a fixed-weight binary switch layer via its exact common unit power."""
    _, inverse = unit_actions(m, m // 4)
    words = set()
    affordable = Counter()
    for left, right in pairs:
        # Choose width bits out of 2*width. If j come from the second group,
        # the common exponent (#first - #second - width) is -2j.
        for j in range(width + 1):
            ql, qr = energy(left), energy(right)
            if ql + qr <= cap and max(ql, qr) <= 2 * min(ql, qr):
                word = tuple(x for pair in zip(left, right) for x in pair)
                assert not evaluate(word, omega, p)
                words.add(word)
                affordable[ql + qr] += comb(width, j) ** 2
            if j != width:
                left = add_shifts(add_shifts(left, inverse), inverse)
                right = add_shifts(add_shifts(right, inverse), inverse)
    total = len(pairs) * comb(2 * width, width)
    return words, dict(sorted(affordable.items())), total


def select(n, p, omega, all_powers, stress=False):
    m = n // 2
    theta = omega * omega % p
    rows = reduce_rows(native_basis(n, p, omega), 0.75)
    cap = min(map(energy, rows))
    # Only the observed incumbent determines the pool. Both physical parities
    # of every strictly longer row may supply either side of a new pair.
    halves = {
        tuple(int(x) for x in row[parity::2])
        for row in rows if energy(row) > cap
        for parity in (0, 1) if any(row[parity::2])
    }
    actions = {j: unit_actions(m, j) for j in range(1, m // 2)}
    basis = (1,) + (0,) * (m - 1)
    for direct, inverse in actions.values():
        assert add_shifts(add_shifts(basis, direct), inverse) == basis
    catalog = defaultdict(set)
    for source in halves:
        for unit, word in unit_orbit(source, actions, cap, all_powers):
            residue = evaluate(word, theta, p)
            if residue:
                key = pow(residue, 2 * m, p)
                catalog[key].add(Arm(word, unit, residue, energy(word)))

    rotations = {pow(theta, j, p): j for j in range(2 * m)}
    assert len(rotations) == 2 * m and pow(omega, 2 * m, p) == p - 1
    words = set()
    bare = set()
    one_bare = set()
    all_words = set()
    all_bare = set()
    all_one_bare = set()
    left_bare, right_bare = set(), set()
    comparisons = 0
    records = 0
    all_records = 0
    shared_pairs = []
    for key, left in catalog.items():
        for a in left:
            for b in catalog.get(-key % p, ()):
                comparisons += 1
                j = rotations[-a.residue * pow(omega * b.residue, -1, p) % p]
                right = shift(b.word, j)
                if stress:
                    shared_pairs.append((a.word, right))
                if a.cost + b.cost > cap:
                    continue
                word = tuple(x for pair in zip(a.word, right) for x in pair)
                assert not evaluate(word, omega, p) and energy(word) == a.cost + b.cost
                all_words.add(word)
                all_records += 1
                if a.unit[1] == 0 or b.unit[1] == 0:
                    all_one_bare.add(word)
                if a.unit[1] == 0:
                    left_bare.add(word)
                if b.unit[1] == 0:
                    right_bare.add(word)
                if a.unit[1] == b.unit[1] == 0:
                    all_bare.add(word)
                if max(a.cost, b.cost) > 2 * min(a.cost, b.cost):
                    continue
                words.add(word)
                records += 1
                if a.unit[1] == 0 or b.unit[1] == 0:
                    one_bare.add(word)
                if a.unit[1] == b.unit[1] == 0:
                    bare.add(word)
    summary = {
        'cap': cap, 'source halves': len(halves), 'keys': len(catalog),
        'records': sum(map(len, catalog.values())), 'crosses': comparisons,
        'balanced hits': records, 'distinct': dict(sorted(Counter(map(energy, words)).items())),
        'bare': dict(sorted(Counter(map(energy, bare)).items())),
        'one side bare': dict(sorted(Counter(map(energy, one_bare)).items())),
        'full hits': all_records, 'full distinct': dict(sorted(Counter(map(energy, all_words)).items())),
        'full bare': dict(sorted(Counter(map(energy, all_bare)).items())),
        'full one side bare': dict(sorted(Counter(map(energy, all_one_bare)).items())),
        'full left bare': dict(sorted(Counter(map(energy, left_bare)).items())),
        'full right bare': dict(sorted(Counter(map(energy, right_bare)).items())),
    }
    if stress:
        reread, counts, total = long_shared_register(shared_pairs, m, p, omega, cap)
        assert reread == words and counts == {4: 10} and total == 144 * comb(128, 64)
        summary['shared layer'] = (counts, total)
    return words, all_words, summary


def main():
    for p, omega in ((92801, 77597), (70529, 60389), (67073, 1266)):
        checked, minima = first_shell_audit(64, p, omega)
        assert checked == 341504 and len(minima) == 128
        if p == 67073:
            assert all(sorted((energy(x[::2]), energy(x[1::2]))) == [1, 3] for x in minima)
        old = set(), set()
        for all_powers in (False, True):
            found, full, summary = select(64, p, omega, all_powers, p == 92801 and all_powers)
            if all_powers:
                assert old == (found, full)
            old = found, full
            exact = {word for word in found if energy(word) == 4}
            assert exact == found & minima
            assert {word for word in full if energy(word) == 4} == full & minima
            assert full == found and summary['full hits'] == summary['balanced hits']
            if p == 92801:
                assert not summary['full bare'] and not summary['full one side bare']
                assert not summary['full left bare'] and not summary['full right bare']
            if not all_powers:
                if p == 92801:
                    assert summary['cap'] == 5 and len(found) == len(exact) == 6
                    assert not summary['one side bare']
                    target = tuple(-1 if j in (6, 31, 53) else int(j == 18) for j in range(64))
                    assert target in found
                elif p == 70529:
                    assert len(exact) == 2 and not summary['bare']
                else:
                    assert found and not exact
            print(f'p={p}, all powers={all_powers}: {summary}, distinct minima={len(exact)}')


if __name__ == '__main__':
    main()
