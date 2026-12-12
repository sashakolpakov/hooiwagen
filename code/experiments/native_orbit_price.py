"""Exact native shell decision with stochastic rounded rows and orbit-Gram NO certificates.

Runs two bounded replay cases using only the Python standard library. All decisions,
band DP, matrix arithmetic and certificate checks use integers or exact fractions.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
import random


def centered(value, modulus):
    residue = value % modulus
    return residue - modulus if 2 * residue > modulus else residue


def sample_row(powers, prime, modulus, rng):
    multiplier = rng.randrange(prime)
    row = []
    error_numerators = []
    for power in powers:
        raw = modulus * centered(multiplier * power, prime)
        floor, remainder = divmod(raw, prime)
        rounded = floor + (rng.randrange(prime) < remainder)
        row.append(rounded)
        error_numerators.append(prime * rounded - raw)
    return row, error_numerators


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def rotation(word):
    return (-word[-1],) + tuple(word[:-1])


def first_in_band(row, energy, modulus, width, work):
    """Return the lexicographically first word at exact energy in the centered band."""
    n = len(row)
    work['DP calls'] += 1
    work['sum DP moduli'] += modulus
    bits = (n + 1) * (energy + 1) * modulus
    work['peak suffix payload bits (bound)'] = max(work['peak suffix payload bits (bound)'], bits)
    mask = (1 << modulus) - 1

    def cycle(support, shift):
        work['bitset shifts'] += 1
        shift %= modulus
        return ((support << shift) & mask) | (support >> (modulus - shift))

    band = sum(1 << r for r in range(modulus) if abs(centered(r, modulus)) <= width)
    suffix = [[0] * (energy + 1) for _ in range(n + 1)]
    suffix[n][0] = 1
    for j in reversed(range(n)):
        for e in range(energy + 1):
            for digit in range(-isqrt(e), isqrt(e) + 1):
                if support := suffix[j + 1][e - digit * digit]:
                    suffix[j][e] |= cycle(support, row[j] * digit)
    if not suffix[0][energy] & band:
        return None

    word = []
    prefix = 0
    remaining = energy
    for j in range(n):
        for digit in range(-isqrt(remaining), isqrt(remaining) + 1):
            trial = prefix + row[j] * digit
            support = suffix[j + 1][remaining - digit * digit]
            if support and cycle(support, trial) & band:
                word.append(digit)
                remaining -= digit * digit
                prefix = trial % modulus
                break
        else:
            raise AssertionError("Suffix reconstruction lost its witness")
    assert remaining == 0 and abs(centered(prefix, modulus)) <= width
    return tuple(word)


def is_psd(matrix):
    """Symmetric diagonal-dominance shortcut and a rational Schur-complement fallback."""
    n = len(matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i))
    if all(matrix[i][i] >= sum(abs(matrix[i][j]) for j in range(n) if j != i)
           for i in range(n)):
        return True, 'Gershgorin'
    a = [[Fraction(v) for v in row] for row in matrix]
    for i in range(n):
        pivot = a[i][i]
        if pivot < 0 or (pivot == 0 and any(a[i][j] for j in range(i+1,n))):
            return False, 'rational Schur'
        if pivot:
            for j in range(i + 1, n):
                for k in range(j, n):
                    a[j][k] -= a[i][j] * a[i][k] / pivot
                    a[k][j] = a[j][k]
    return True, 'rational Schur'


def certify_empty_orbits(errors, prime, energy, width):
    """Each supplied row has an independently DP-certified empty band on the full shell."""
    assert errors
    n = len(errors[0])
    # G is p^2 times the sum of outer products of all rotated errors.
    gram = [[0] * n for _ in range(n)]
    for err in errors:
        v = tuple(err)
        for _ in range(n):
            for i in range(n):
                for j in range(i + 1):
                    gram[i][j] += v[i] * v[j]
            v = rotation(v)
    for i in range(n):
        for j in range(i):
            gram[j][i] = gram[i][j]
    bound = n * len(errors) * width**2 * prime**2
    diff = [[(bound if i == j else 0) - energy * gram[i][j]
             for j in range(n)] for i in range(n)]
    accepted, method = is_psd(diff)
    dd_margin = min(diff[i][i] - sum(abs(diff[i][j]) for j in range(n) if i != j)
                    for i in range(n))
    return accepted, method, dd_margin


@dataclass
class Decision:
    status: str
    modulus: int
    witness: object
    replay_rows: list
    replay_errors: list
    stages: list
    work: Counter


def decide(powers, prime, energy, seed, repetitions=16):
    rng = random.Random(seed)
    width = isqrt(16 * energy - 1) + 1
    q = min(prime, width)
    work = Counter()
    stages = []
    while q < prime:
        empty_rows = []
        errors = []
        for trial in range(1, repetitions + 1):
            row, nums = sample_row(powers, prime, q, rng)
            word = first_in_band(row, energy, q, width, work)
            if word is None:
                empty_rows.append(row)
                errors.append(nums)
            elif dot(word,powers) % prime == 0:
                assert dot(word,word) == energy and any(word)
                stages.append((q, trial, len(errors), 'verified native'))
                return Decision('YES', q, word, [row], [nums], stages, work)
        method = 'too few empty rows'
        if 2 * len(errors) >= repetitions:
            accepted, method, margin = certify_empty_orbits(errors, prime, energy, width)
            work['PSD checks'] += 1
            if accepted:
                stages.append((q, repetitions, len(errors), method, margin))
                return Decision('NO', q, None, empty_rows, errors, stages, work)
        stages.append((q, repetitions, len(errors), method))
        q = min(prime, 2*q)
    word = first_in_band(powers, energy, prime, 0, work)
    stages.append((prime, 1, int(word is None), 'exact native modulus'))
    return Decision('NO' if word is None else 'YES', prime, word, [], [], stages, work)


def physical_words(dimension, cap):
    """Lexicographic enumeration of the physical Euclidean ball, independent of the row DP."""
    word = []
    def visit(left):
        if len(word) == dimension:
            yield tuple(word), cap - left
            return
        for digit in range(-isqrt(left), isqrt(left)+1):
            word.append(digit)
            yield from visit(left - digit*digit)
            word.pop()
    yield from visit(cap)


def run():
    n, prime, omega = 8, 65537, 4
    assert all(prime % d for d in range(2,isqrt(prime)+1))
    assert pow(omega,n,prime) == prime-1
    powers = [pow(omega,j,prime) for j in range(n)]
    assert is_psd([[1,2],[2,4]]) == (True,'rational Schur')
    assert is_psd([[1,2],[2,1]]) == (False,'rational Schur')
    assert is_psd([[0,1],[1,1]]) == (False,'rational Schur')
    assert is_psd([[1,0],[0,0]]) == (True,'Gershgorin')

    cap = 17
    total = Counter()
    native = Counter()
    for word,e in physical_words(n,cap):
        total[e] += 1
        if dot(word,powers) % prime == 0:
            native[e] += 1
    assert sum(total.values()) == 384673
    assert (total[2], total[17], native[17]) == (112, 78624, 16)
    assert min(e for e,count in native.items() if e and count) == 17
    print(f'n={n}, p={prime}, omega={omega}; independently enumerated {sum(total.values())} ball words')
    for energy, expected in ((2,'NO'),(17,'YES')):
        result = decide(powers,prime,energy,20261204 + energy)
        assert result.status == expected and result.modulus < prime
        expected_work = {2: (1536, 144, 49056), 17: (136, 50, 2176)}
        assert (result.modulus, result.work['DP calls'], result.work['sum DP moduli']) == expected_work[energy]
        assert total[energy] > 0 and bool(native[energy]) == (expected == 'YES')
        width = isqrt(16*energy - 1) + 1
        if expected == 'NO':
            assert result.work['PSD checks'] and result.replay_rows
            # Verify each empty unrotated band on every word of this nonempty shell.
            shell = [w for w,e in physical_words(n,energy) if e == energy]
            for row in result.replay_rows:
                assert all(abs(centered(dot(row,w), result.modulus)) > width for w in shell)
            # Check the same property for the actual signed orbit of each row.
            for row in result.replay_rows:
                r = tuple(row)
                for _ in range(n):
                    assert all(abs(centered(dot(r,w), result.modulus)) > width for w in shell)
                    r = rotation(r)
        else:
            [row] = result.replay_rows
            first = next(w for w,e in physical_words(n,energy)
                         if e == energy and abs(centered(dot(row,w), result.modulus)) <= width)
            assert first == result.witness and dot(first,powers) % prime == 0
        print(f'E={energy}, physical={total[energy]}, native={native[energy]}, {result.status}, q={result.modulus}')
        print('  stages',result.stages)
        print('  work',dict(result.work))
        if result.witness:
            print('  verified word',result.witness)

def replay_native_interval():
    # Show an actual improvement of the rotated certificate over its single-row version.
    n, prime, omega = 128, 5233184513, 3567123032
    assert 2**(n//4) <= prime < 2**(n//4+1)
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    assert pow(omega, n, prime) == prime - 1
    powers = [pow(omega, j, prime) for j in range(n)]
    energy, width = 1, 4
    words = [w for w,e in physical_words(n, energy) if e == energy]
    assert len(words) == 2*n and not any(dot(w, powers) % prime == 0 for w in words)
    result = decide(powers, prime, energy, 20261204, repetitions=8)
    assert result.status == 'NO' and result.modulus < prime
    assert (result.modulus, len(result.replay_rows)) == (4096, 7)
    assert (result.work['DP calls'], result.work['sum DP moduli']) == (88, 65504)
    for (row, nums) in zip(result.replay_rows, result.replay_errors, strict=True):
        unrotated_gap = energy*dot(nums, nums) - width**2 * prime**2
        if unrotated_gap <= 0:
            continue
        assert first_in_band(row, energy, result.modulus, width, Counter()) is None
        certified, method, margin = certify_empty_orbits([nums], prime, energy, width)
        if certified:
            assert all(abs(centered(dot(row,w), result.modulus)) > width for w in words)
            print(f'n={n}, p={prime}, omega={omega}; {len(words)} physical unit words, no native')
            print(f'  certified NO at q={result.modulus}, {len(result.replay_rows)} empty rows')
            print(f'  single empty row: bare PSD fails by {unrotated_gap}; {n} rotations pass {method}, margin {margin}')
            print('  work', dict(result.work))
            return
    raise AssertionError('No independently certified single-row separation in the fixed replay')


if __name__ == '__main__':
    run()
    replay_native_interval()
