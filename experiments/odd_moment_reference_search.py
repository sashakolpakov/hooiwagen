"""Classical exact sparse repairs of input-only dense lattice references.

Run: python3 experiments/odd_moment_reference_search.py
Requires python-flint (replayed with 0.9.0). No oracle, saved minimum or
planted word is used. The filename does not denote an odd-moment oracle.

The finite sweep uses n=32,64 and the first 12 split primes >=2^(n/4).
Each input supplies five .75-LLL bases: native and syndrome multipliers1..4.
Punctures and half-rounds use the 16 shortest rows in each source. The model
is f=beta*g with <=r coordinate replacements, beta>0 rational, r=1,2,
and support(g)>2r. Positive beta loses no existence case because +/-f are
both native. beta=0 is deliberately excluded. Physical verification is exact.

The one-edit pass was added after the initial two-edit sweep missed all
inputs. Both are now explicit fixed menus. Independent global references
run after the ENTIRE acquisition sweep. No uniform coverage/QP claim follows.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from time import perf_counter

from flint import fmpz, fmpz_mat


def energy(x):
    return sum(a * a for a in x)


def support(x):
    return sum(a != 0 for a in x)


def syndrome(x, weights, p):
    return sum(a * b for a, b in zip(x, weights)) % p


def repair_reference(g, weights, p, bound, edits, work):
    """All rational scales are covered: among r+1 occupied pivots one is unedited.
    At that pivot beta=f_i/g_i with |f_i|<=sqrt(B). Fractional coordinates are
    forced edits. Remaining replacements are joined by their native syndrome.
    """
    assert edits == 2 and support(g) > 2 * edits
    radius = isqrt(bound)
    pivots = [i for i, a in enumerate(g) if a][: edits + 1]
    scales = sorted(
        {
            Fraction(a, g[i])
            for i in pivots
            for a in range(-radius, radius + 1)
            if a * g[i] > 0
        }
    )
    for beta in scales:
        work["scales"] += 1
        a, b = beta.numerator, beta.denominator
        forced = {i for i, value in enumerate(g) if a * value % b}
        if len(forced) > edits:
            work["fractional_rejections"] += 1
            continue
        base = tuple(a * value // b for value in g)
        q0 = energy(base)
        removable = sum(base[i] ** 2 for i in forced)
        optional = sorted(
            (base[i] ** 2 for i in range(len(g)) if i not in forced), reverse=True
        )
        if q0 - removable - sum(optional[: edits - len(forced)]) > bound:
            work["outside_energy_rejections"] += 1
            continue
        # Atom = coordinate, replacement digit, energy change, syndrome change.
        atoms = [(-1, 0, 0, 0)]
        for i, value in enumerate(base):
            for digit in range(-radius, radius + 1):
                if digit != value or i in forced:
                    atoms.append(
                        (
                            i,
                            digit,
                            digit * digit - value * value,
                            (digit - value) * weights[i] % p,
                        )
                    )
        buckets = defaultdict(list)
        for atom in atoms:
            buckets[atom[3]].append(atom)
        target = -syndrome(base, weights, p) % p
        work["atom_records"] += len(atoms)
        for left in atoms:
            work["hash_queries"] += 1
            for right in buckets.get((target - left[3]) % p, ()):
                work["bucket_records"] += 1
                i, j = left[0], right[0]
                if i > j or (i == j and i != -1):
                    continue
                positions = {k for k in (i, j) if k >= 0}
                if not forced <= positions:
                    continue
                q = q0 + left[2] + right[2]
                if not 0 < q <= bound:
                    continue
                word = list(base)
                for coordinate, digit, _, _ in (left, right):
                    if coordinate >= 0:
                        word[coordinate] = digit
                word = tuple(word)
                actual_edits = [
                    k for k in range(len(g)) if Fraction(word[k]) != beta * g[k]
                ]
                assert len(actual_edits) <= edits and len(actual_edits) < support(g) / 2
                assert energy(word) == q and syndrome(word, weights, p) == 0
                work["verified_hits"] += 1
                yield word, beta, tuple(actual_edits)


def records(weights, positions, size, p, work):
    for sites in combinations(positions, size):
        for signs in product((-1, 1), repeat=size):
            work["unit_records"] += 1
            yield (
                sum(sign * weights[i] for i, sign in zip(sites, signs)) % p,
                tuple(zip(sites, signs)),
            )


def independent_reference(n, p, weights, through=6):
    """Complete through six, using root rotation to fix one unit digit to +1.
    For these energies the only other pattern is one doubled coordinate.
    """
    assert 1 <= through <= 6 and p > 2 and all(2 * w % p for w in weights)
    work = Counter()
    for q in range(1, through + 1):
        left_size = (q - 1) // 2
        left = defaultdict(list)
        for residue, record in records(weights, range(1, n), left_size, p, work):
            left[residue].append(record)
        for residue, right in records(weights, range(1, n), q - 1 - left_size, p, work):
            for lrecord in left.get((-1 - residue) % p, ()):
                work["pair_checks"] += 1
                if {i for i, _ in lrecord}.isdisjoint(i for i, _ in right):
                    word = [0] * n
                    word[0] = 1
                    for i, value in lrecord + right:
                        word[i] = value
                    assert energy(word) == q and syndrome(word, weights, p) == 0
                    return q, tuple(word), work
        if q >= 5:
            # Rotate one of the unit digits to the constant coordinate.
            for residue, singles in records(weights, range(1, n), q - 5, p, work):
                occupied = {i for i, _ in singles}
                for i in range(1, n):
                    if i in occupied:
                        continue
                    for doubled in (-2, 2):
                        work["double_tests"] += 1
                        if (1 + residue + doubled * weights[i]) % p == 0:
                            word = [0] * n
                            word[0], word[i] = 1, doubled
                            for j, value in singles:
                                word[j] = value
                            assert energy(word) == q and syndrome(word, weights, p) == 0
                            return q, tuple(word), work
    return None, None, work


def triples(n, count):
    h = 2 * n
    p = ((1 << (n // 4)) - 1 + h - 1) // h * h + 1
    emitted = 0
    while emitted < count:
        if fmpz(p).is_prime():
            generator = 2
            while pow(pow(generator, (p - 1) // h, p), n, p) != p - 1:
                generator += 1
            yield n, p, pow(generator, (p - 1) // h, p)
            emitted += 1
        p += h


def anchors(n, p, omega, work):
    weights = tuple(pow(omega, i, p) for i in range(n))
    inverse = pow(weights[-1], -1, p)
    native = [
        [int(i == j) for j in range(n - 1)] + [-weights[i] * inverse % p]
        for i in range(n - 1)
    ] + [[0] * (n - 1) + [p]]
    sources = [("native", 1, native)]
    for multiplier in range(1, 5):
        centered = [(multiplier * w + p // 2) % p - p // 2 for w in weights]
        sources.append(
            (
                "embedded",
                multiplier,
                [[int(i == j) for j in range(n)] + [centered[i]] for i in range(n)]
                + [[0] * n + [p]],
            )
        )
    pool, native_best = {}, None
    for name, multiplier, rows in sources:
        matrix = fmpz_mat(rows)
        reduced, transform = matrix.lll(
            delta=0.75, eta=0.51, gram="exact", transform=True
        )
        assert (
            abs(matrix.det()) == p
            and abs(transform.det()) == 1
            and transform * matrix == reduced
        )
        work["lll_calls"] += 1
        raw = []
        for j, row in enumerate(reduced.tolist()):
            g = tuple(map(int, row[:n]))
            if not any(g):
                continue
            assert syndrome(g, weights, p) == (
                0 if name == "native" else int(row[-1]) * pow(multiplier, -1, p) % p
            )
            origin = name, multiplier, j
            pool.setdefault(g, origin)
            raw.append((g, origin))
            work["raw_rows"] += 1
        if name == "native":
            native_best = min(energy(g) for g, _ in raw)
        for g, origin in sorted(raw, key=lambda z: (energy(z[0]), z[1]))[:16]:
            for i, value in enumerate(g):
                if value:
                    word = g[:i] + (0,) + g[i + 1 :]
                    if any(word):
                        pool.setdefault(word, ("puncture", origin, i))
                    work["punctures_generated"] += 1
            for rounding in (0, 1):
                word = tuple((a + rounding) // 2 for a in g)
                if any(word):
                    pool.setdefault(word, ("half-round", origin, rounding))
                work["roundings_generated"] += 1
    return (
        weights,
        native_best,
        sorted(pool.items(), key=lambda z: (energy(z[0]), z[1])),
    )


def repair_one(g, weights, inverses, p, bound, work):
    """Complete rational-scale one-edit search; one residue inversion per query."""
    assert support(g) > 2 and p > 2 * isqrt(bound)
    radius = isqrt(bound)
    pivots = [i for i, value in enumerate(g) if value][:2]
    scales = sorted(
        {
            Fraction(a, g[i])
            for i in pivots
            for a in range(-radius, radius + 1)
            if a * g[i] > 0
        }
    )
    for beta in scales:
        work["r1_scales"] += 1
        a, b = beta.numerator, beta.denominator
        forced = {i for i, value in enumerate(g) if a * value % b}
        if len(forced) > 1:
            work["r1_fractional_rejections"] += 1
            continue
        base = tuple(a * value // b for value in g)
        q0 = energy(base)
        if q0 - max(value * value for value in base) > bound:
            work["r1_outside_energy_rejections"] += 1
            continue
        residue = syndrome(base, weights, p)
        for i in sorted(forced) if forced else range(len(g)):
            work["r1_residue_queries"] += 1
            digit = (base[i] - residue * inverses[i] + p // 2) % p - p // 2
            q = q0 - base[i] ** 2 + digit**2
            if not 0 < q <= bound or digit == beta * g[i]:
                continue
            word = base[:i] + (digit,) + base[i + 1 :]
            assert energy(word) == q and syndrome(word, weights, p) == 0
            assert [j for j in range(len(g)) if Fraction(word[j]) != beta * g[j]] == [i]
            work["r1_verified_hits"] += 1
            yield word, beta, (i,)


def main():
    started, aggregate, results = perf_counter(), Counter(), []
    inputs = [triple for n in (32, 64) for triple in triples(n, 12)]
    print(
        "FINAL GRID: 24 consecutive inputs, 5 LLL sources/input, multipliers1..4, "
        "16 augmented rows/source, support(g)>2r, r in{1,2}; no reference feedback. "
        "r1 added after an unsuccessful r2-only pass.",
        flush=True,
    )
    for n, p, omega in inputs:
        work = Counter()
        weights, baseline, pool = anchors(n, p, omega, work)
        pool_best = min(energy(g) for g, _ in pool if syndrome(g, weights, p) == 0)
        inverses = tuple(pow(w, -1, p) for w in weights)
        raw_lookup = {
            origin: g for g, origin in pool if origin[0] in ("native", "embedded")
        }
        best, certificate = baseline, None
        for g, origin in pool:
            parent = raw_lookup.get(origin[1]) if origin[0] == "puncture" else None
            if support(g) > 2:
                work["r1_references"] += 1
                for word, beta, edits in repair_one(
                    g, weights, inverses, p, baseline - 1, work
                ):
                    if energy(word) < best:
                        best, certificate = (
                            energy(word),
                            (word, g, origin, beta, edits, 1, parent),
                        )
            if support(g) <= 4:
                continue
            work["references"] += 1
            for word, beta, edits in repair_reference(
                g, weights, p, baseline - 1, 2, work
            ):
                if edits and energy(word) < best:
                    best, certificate = (
                        energy(word),
                        (word, g, origin, beta, edits, 2, parent),
                    )
        aggregate.update(work)
        results.append(
            (n, p, omega, weights, baseline, pool_best, best, certificate, work)
        )
        print(
            f"SEARCH n={n} p={p} omega={omega}: nativeLLL={baseline}, "
            f"poolNative={pool_best}, repaired={best}, r1refs={work['r1_references']}, "
            f"r2refs={work['references']}, r1queries={work['r1_residue_queries']}, "
            f"r2queries={work['hash_queries']}",
            flush=True,
        )
    search_seconds = perf_counter() - started
    improvements, beyond_pool, certified, post_lll = 0, 0, 0, 0
    # Every reference computation follows the ENTIRE predeclared acquisition sweep.
    for n, p, omega, weights, baseline, pool_best, best, certificate, work in results:
        if certificate is None:
            continue
        improvements += 1
        beyond_pool += best < pool_best
        minimum, reference, reference_work = independent_reference(n, p, weights)
        assert minimum is None or minimum <= best
        certified += minimum == best
        word, g, origin, beta, edits, model, parent = certificate
        print(
            f"IMPROVEMENT inputNo={inputs.index((n, p, omega)) + 1}, "
            f"input={(n, p, omega)}, {baseline}->{best}, "
            f"beyondPool={best < pool_best}, independentMinimum={minimum}, "
            f"r={model}, source={origin}, q(g)={energy(g)}, support(g)={support(g)}, "
            f"beta={beta}, edits={edits}"
        )
        print(
            f"  g={[(i, a) for i, a in enumerate(g) if a]}, "
            f"word={[(i, a) for i, a in enumerate(word) if a]}, "
            f"referenceWork={dict(reference_work)}; work={dict(work)}"
        )
        if parent:
            print(
                f"  original input row={[(i, a) for i, a in enumerate(parent) if a]}, "
                f"syndrome={syndrome(parent, weights, p)}, g syndrome={syndrome(g, weights, p)}"
            )
        if best < pool_best:
            inverse = pow(weights[-1], -1, p)
            rows = [
                [int(i == j) for j in range(n - 1)] + [-weights[i] * inverse % p]
                for i in range(n - 1)
            ] + [[0] * (n - 1) + [p]]
            reduced = fmpz_mat(rows).lll(delta=0.99, eta=0.51, gram="exact")
            post_lll += 1
            print(
                f"  post-search .99 native LLL control={min(energy(row) for row in reduced.tolist())}"
            )
    assert (improvements, beyond_pool, certified) == (2, 1, 2)
    print(
        f"PASS: inputs={len(inputs)}, strictRepairImprovements={improvements}, "
        f"strictBeyondAugmentedPool={beyond_pool}, globallyCertified={certified}, "
        f"r2VerifiedCandidates={aggregate['verified_hits']}, postSearchLLLControls={post_lll}, "
        f"searchSeconds={search_seconds:.3f}, totalSeconds={perf_counter() - started:.3f}, "
        f"aggregate={dict(aggregate)}"
    )


if __name__ == "__main__":
    main()
