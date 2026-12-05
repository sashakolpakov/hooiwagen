"""Choose and certify a native local section without a full rational sketch."""

from functools import cache
from itertools import combinations, product
from math import isqrt
from random import Random

import numpy as np
from composite_native_laurent_cut import Cyclic, Quotient, symmetric_lift
from congruence_dither_anchors import dot
from flint import fmpq_mat, fmpz_mat, nmod_poly
from integral_laurent_fixture import (
    RAW,
    WEIGHTS,
    E,
    M,
    N,
    P,
    data_matrices,
    ident,
    invariants,
    modular_image,
    shell,
    stack,
)

BOUND = isqrt(E * sum(a * a for a in RAW))
MODULI = (2, 3, 5)
PRECISION = 900


def address_steps(state, h, w, period):
    energy, score, residue = state
    cap = isqrt(E - energy)
    for digit in range(-cap, cap + 1):
        carry, target = divmod(residue + h * digit, period)
        yield (energy + digit * digit, score + w * digit, target), carry, digit


def compile_atoms(ring):
    one = np.zeros((N + 1, ring.degree), dtype=np.int64)
    one[0] = ring.power(0)
    layer = {(0, 0, 0): one}
    transitions = 0
    for i, (h, w) in enumerate(zip(RAW, WEIGHTS), 1):
        following = {}
        for state, payload in layer.items():
            for new, carry, digit in address_steps(state, h, w, M):
                moved = ring.multiply(payload, carry)
                moved[i] += digit * moved[0]
                if new in following:
                    following[new] += moved
                else:
                    following[new] = moved
                transitions += 1
        for value in following.values():
            value %= ring.modulus
        layer = following
    return {(s, r): v for (e, s, r), v in layer.items() if e == E}, transitions


def extrema(period):
    layer = {(0, 0, 0): (0, 0)}
    tests = 0
    for h, w in zip(RAW, WEIGHTS):
        following = {}
        for state, (lo, hi) in layer.items():
            for new, _, digit in address_steps(state, h, w, period):
                a, b = lo + h * digit, hi + h * digit
                if new in following:
                    u, v = following[new]
                    a, b = min(a, u), max(b, v)
                following[new] = (a, b)
                tests += 1
        layer = following
    return {(s, r): (lo, hi) for (e, s, r), (lo, hi) in layer.items() if e == E}, tests


def outside(target, interval):
    return interval is None or not interval[0] <= target <= interval[1]


def matrix(ring, atoms, score, target, earlier):
    residue = target % M
    values = [ring.power(target // M), *atoms[score, residue]]
    for old in earlier:
        values.extend(atoms[old, residue])
    return fmpz_mat(np.array(values).T.tolist())


def observation(score, target, earlier, samples):
    matrices = [matrix(ring, atoms, score, target, earlier) for ring, atoms in samples]
    combined = fmpz_mat([row for mat in matrices for row in mat.tolist()])
    return data_matrices(combined, N, [(WEIGHTS, score), (RAW, target)])


def short_rows():
    for degree in (1, 2):
        for sites in combinations(range(N), degree):
            for signs in product((1, -1), repeat=degree - 1):
                mark = [0] * N
                for site, sign in zip(sites, (1, *signs)):
                    mark[site] = sign
                yield mark


def correction(w, d, mark, output_modulus, precision):
    # Solve W h = (precision/output_modulus) D mark over Z/precision.
    nrows, ncols = w.nrows(), w.ncols()
    row = ((precision // output_modulus) * d * fmpz_mat([mark]).transpose()).transpose()
    normal, change = stack(w.transpose(), precision * ident(nrows)).hnf(transform=True)
    head = fmpz_mat(normal.tolist()[:nrows])
    coeff = fmpq_mat(row) * fmpq_mat(head).inv()
    assert all(x.denominator == 1 for x in coeff.tolist()[0])
    integer = fmpz_mat([[int(x) for x in coeff.tolist()[0]]])
    source = integer * fmpz_mat(change.tolist()[:nrows])
    return [int(x) % precision for x in source.tolist()[0][:ncols]]


def candidates(w, b, d):
    for prime in MODULI:
        precision = prime * prime
        try:
            rep, directions = modular_image(w, b, d, precision)
            _, direct = modular_image(w, b, d, prime)
        except AssertionError:
            # No affine singleton section at this precision.
            continue
        for mark in short_rows():
            column = fmpz_mat([mark]).transpose()
            if any(int(row[0]) % prime for row in (directions * column).tolist()):
                continue
            if not any(int(row[0]) % prime for row in (direct * column).tolist()):
                continue
            h = correction(w, d, mark, prime, precision)
            residue = dot(rep, mark) % prime
            assert dot(b, h) % precision == prime * residue
            yield prime, mark, residue, h


def verifier(prime, rng):
    modulus, degree = prime * prime, 40
    while True:
        coefficients = [1, *(rng.randrange(prime) for _ in range(degree - 1)), 1]
        defining = nmod_poly(coefficients, prime)
        _, factors = defining.factor()
        if len(factors) == 1 and factors[0][1] == 1:
            break
    while True:
        digits = [rng.randrange(prime) for _ in range(degree)]
        if any(digits):
            break
    point = nmod_poly(digits, modulus)
    inverse = pow(nmod_poly(digits, prime), prime**degree - 2, defining)
    inverse = nmod_poly([int(x) for x in inverse], modulus)
    inverse = inverse * (2 - point * inverse) % nmod_poly(coefficients, modulus)
    ring = Quotient(modulus, coefficients, point, inverse)
    atoms, work = compile_atoms(ring)
    return ring, atoms, work


def passes(ring, atoms, score, target, earlier, prime, mark, h):
    w, _, d = data_matrices(
        matrix(ring, atoms, score, target, earlier),
        N,
        [(WEIGHTS, score), (RAW, target)],
    )
    residual = prime * d * fmpz_mat([mark]).transpose() - w * fmpz_mat([h]).transpose()
    return all(int(row[0]) % (prime * prime) == 0 for row in residual.tolist())


def window(score, target, prime, mark, residue):
    @cache
    def suffix(i, used, reading, raw, marked):
        if i == N:
            return (
                used == E
                and reading == score
                and raw == target % M
                and marked == residue
            )
        for new, value in steps(i, used, reading, raw, marked):
            if suffix(i + 1, *new):
                return True
        return False

    def steps(i, used, reading, raw, marked):
        cap = isqrt(E - used)
        for digit in range(-cap, cap + 1):
            yield (
                (
                    used + digit * digit,
                    reading + WEIGHTS[i] * digit,
                    (raw + RAW[i] * digit) % M,
                    (marked + mark[i] * digit) % prime,
                ),
                digit,
            )

    def emit(i, state, prefix):
        if i == N:
            yield prefix
            return
        for new, value in steps(i, *state):
            if suffix(i + 1, *new):
                yield from emit(i + 1, new, (*prefix, value))

    start = (0, 0, 0, 0)
    words = list(emit(0, start, ())) if suffix(0, *start) else []
    return words, suffix.cache_info().currsize


def choose(samples, base, refined, rng):
    sample_bank = samples[0][1]
    reused = {}
    trials = 0
    validation_work = 0
    checks = 0
    windows = 0
    prefix_work = 0
    for score in sorted({s for s, _ in sample_bank}):
        for target in range(-(BOUND // P) * P, BOUND + 1, P):
            residue = target % M
            if (score, residue) not in sample_bank or outside(
                target, refined.get((score, target % (3 * M)))
            ):
                continue
            earlier = [
                old
                for old in sorted(
                    {s for s, r in sample_bank if s < score and r == residue}
                )
                if outside(target, base.get((old, residue)))
                or outside(target, refined.get((old, target % (3 * M))))
            ]
            w, b, d = observation(score, target, earlier, samples)
            trials += 1
            for prime, mark, selected, h in candidates(w, b, d):
                checks += 1
                if prime not in reused:
                    ring, atoms, work = verifier(prime, rng)
                    reused[prime] = ring, atoms
                    validation_work += work
                ring, atoms = reused[prime]
                if not passes(ring, atoms, score, target, earlier, prime, mark, h):
                    continue
                words, probes = window(score, target, prime, mark, selected)
                windows += 1
                prefix_work += probes
                found = [word for word in words if dot(RAW, word) == target]
                if found:
                    return (
                        score,
                        target,
                        earlier,
                        prime,
                        mark,
                        selected,
                        h,
                        words,
                        found,
                        trials,
                        validation_work,
                        probes,
                        (checks, windows, prefix_work),
                    )
                # Every certified correction preserves the singleton on this
                # arm if it exists. An exhaustive miss rejects that hypothesis.
                break
    raise AssertionError("No certified local window returned a native word")


def exact_bank(score, target, earlier):
    raw = {}
    used_scores = [score, *earlier]
    columns = 1 + len(used_scores) * (N + 1)
    raw[target] = [1] + [0] * (columns - 1)
    for f in shell(N, E):
        reading, a = dot(WEIGHTS, f), dot(RAW, f)
        if reading not in used_scores or a % M != target % M:
            continue
        index = 1 + used_scores.index(reading) * (N + 1)
        row = raw.setdefault(a, [0] * columns)
        for j, digit in enumerate((1, *f)):
            row[index + j] += digit
    return fmpz_mat(list(raw.values()))


def projection_sketch(score, target, earlier):
    pool = {}
    work = 0
    for period in range(2, 13):
        ring = Cyclic(period)
        atoms, tests = compile_atoms(ring)
        pool[period] = symmetric_lift(
            matrix(ring, atoms, score, target, earlier), ring.modulus
        )
        work += tests
    best = None
    for i, j in combinations(pool, 2):
        source = stack(pool[i], pool[j])
        constraints, _, _ = data_matrices(source, N, [(WEIGHTS, score), (RAW, target)])
        weights = invariants(constraints)
        priority = (len(weights), -weights[-1], -j)
        if best is None or priority > best[0]:
            best = (priority, (i, j), source.rank(), len(weights), weights[-1])
    assert best is not None
    return (*best[1:], work)


def main():
    rng = Random(116)
    base, base_work = extrema(M)
    refined, refined_work = extrema(3 * M)
    samples = []
    sketch_work = 0
    for _ in range(2):
        coefficients = [1, *(rng.randrange(PRECISION) for _ in range(23)), 1]
        ring = Quotient(PRECISION, coefficients)
        atoms, tests = compile_atoms(ring)
        samples.append((ring, atoms))
        sketch_work += tests
    (
        score,
        target,
        earlier,
        prime,
        mark,
        residue,
        h,
        words,
        found,
        trials,
        validation_work,
        probes,
        all_work,
    ) = choose(samples, base, refined, rng)
    actual = exact_bank(score, target, earlier)
    w_a, b_a, d_a = data_matrices(actual, N, [(WEIGHTS, score), (RAW, target)])
    assert dot(b_a, h) % (prime * prime) == prime * residue
    difference = (
        prime * d_a * fmpz_mat([mark]).transpose() - w_a * fmpz_mat([h]).transpose()
    )
    assert all(int(row[0]) % (prime * prime) == 0 for row in difference.tolist())
    periods, coarse_rank, constraint_rank, exponent, low_work = projection_sketch(
        score, target, earlier
    )
    assert coarse_rank < actual.rank()
    assert (periods, coarse_rank, constraint_rank, exponent) == ((11, 12), 17, 16, 6)
    assert len(invariants(w_a)) == constraint_rank and invariants(w_a)[-1] == exponent
    _, direct = modular_image(w_a, b_a, d_a, prime)
    assert any(
        int(row[0]) % prime for row in (direct * fmpz_mat([mark]).transpose()).tolist()
    )
    assert (score, target, prime, mark, residue) == (
        -11,
        0,
        2,
        [1, 0, 0, 0, 1, 0, 0, 0],
        0,
    )
    assert found == [(-1, 1, 0, 0, 1, 1, 1, -1)]
    assert all(dot(RAW, word) % P for grade in range(1, E) for word in shell(N, grade))
    print(
        f"blind score/carry trial {trials}: score {score}, target {target}, earlier zeros {earlier}"
    )
    print(
        f"projection control periods {periods}, full rank {coarse_rank} versus exact "
        f"{actual.rank()}, projected rank {constraint_rank}, exponent {exponent}, "
        f"{low_work} control transitions"
    )
    print(
        f"p-free transfer transitions: extrema {base_work + refined_work}, "
        f"proposals {sketch_work}, fresh validation {validation_work}"
    )
    print(
        f"mod-{prime**2} correction certifies x0+x4=0 mod2; {len(words)} physical words, {probes} prefix states"
    )
    print(f"all correction checks / physical windows / prefix states: {all_work}")
    print(f"verified native minimum {found[0]}")


if __name__ == "__main__":
    main()
