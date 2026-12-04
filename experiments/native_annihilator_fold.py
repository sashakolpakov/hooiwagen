"""Replay Gaussian and quartic annihilator folds on native degree-16 inputs (python-flint)."""

from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import isqrt, prod

from flint import acb, arb, ctx, fmpq_mat, fmpz_mat
from native_syndrome_spectral_cut import (
    AffineBall,
    Slice,
    complement_basis,
    content_index,
    dot,
    energy,
    evaluate,
    field_values,
    native_basis,
    projected_words,
    reduce_rows,
    times_x,
)


def rotations(word):
    for _ in word:
        yield word
        word = times_x(word)


def gaussian_generator(p, theta):
    # Positive first coefficient fixes part of the harmless Gaussian unit choice.
    limit = isqrt(p)
    return next(
        (a, b)
        for a in range(1, limit + 1)
        for b in range(-limit, limit + 1)
        if a * a + b * b == p and (a + b * theta) % p == 0
    )


def short_marks(n):
    # Every nonzero t of energy <= 3 has only unit digits and a signed rotation of this form.
    for weight in range(1, 4):
        for sites in combinations(range(1, n), weight - 1):
            for signs in product((-1, 1), repeat=weight - 1):
                yield ((0, 1), *zip(sites, signs))


def inspect_donor(n, d, p, omega, g, generator):
    assert content_index(g, d) == 1 and evaluate(g, omega, p)
    a, b = generator
    j = [0] * n
    j[0], j[d] = a, b
    assert evaluate(j, omega, p) == 0
    # t -> t*j/G in the integral power basis. Integrality plus the native
    # check makes this direction legal for every Gaussian multiple of j.
    g_matrix = fmpz_mat(list(rotations(g)))
    original_map = fmpz_mat(list(rotations(j))) * g_matrix.inv()
    m = n // d
    mods = [abs(value) ** 2 for value in field_values(g)]
    maxima = [reduce(arb.max, mods[s::m]) for s in range(m)]
    roots = [(acb(i) / n).exp_pi_i() for i in range(1, 2 * n, 2)]
    monomials = [[root**s for s in range(n)] for root in roots]
    integral_count = 0
    passing_count = 0
    best = best_cost = None
    for mark in short_marks(n):
        t = [0] * n
        for s, sign in mark:
            t[s] = sign
        result = (fmpq_mat([t]) * original_map).tolist()[0]
        if any(c.denominator != 1 for c in result):
            continue
        f = tuple(map(int, result))
        assert evaluate(f, omega, p) == 0
        integral_count += 1
        energies = [
            abs(sum(sign * row[s] for s, sign in mark)) ** 2 / modulus
            for row, modulus in zip(monomials, mods)
        ]
        kappa = reduce(arb.max, (maxima[s] * sum(energies[s::m]) / d for s in range(m)))
        # The two Gaussian embedding fibers are complex conjugates. Since
        # |j|^2=p on both, their averages for |t/G|^2 are exactly q(f)/p.
        assert kappa.overlaps(maxima[0] * energy(f) / p)
        if kappa < d:
            passing_count += 1
            if best is None or energy(f) < best[2]:
                best = kappa, mark, energy(f)
        else:
            assert kappa > d, "unresolved threshold"
        if best_cost is None or energy(f) < best_cost[0]:
            best_cost = energy(f), mark, f
    return integral_count, passing_count, best, best_cost


def replay(p, omega):
    n, d = 16, 8
    assert pow(omega, n, p) == p - 1
    generator = gaussian_generator(p, pow(omega, d, p))
    rows = complement_basis(n, p, omega, d)[:2]
    donors = []
    print(
        {
            "p": p,
            "omega": omega,
            "generator": generator,
            "normalized_trials": sum(1 for _ in short_marks(n)),
        }
    )
    for index, g in enumerate(rows, 1):
        content = content_index(g, d)
        if content != 1 or not evaluate(g, omega, p):
            print(
                {
                    "row": index,
                    "content_index": content,
                    "native_evaluation": evaluate(g, omega, p),
                }
            )
            continue
        integral, passing, best, upper = inspect_donor(n, d, p, omega, g, generator)
        print(
            {
                "row": index,
                "integral": integral,
                "passing": passing,
                "best_kappa": None if best is None else str(best[0]),
                "distortion_mark": None if best is None else best[1],
                "upper": upper,
            }
        )
        donors.append((index, g, best, upper))

    # Solve just the zero constant-slot section before independently enumerating P.
    cap = min(upper[0] for _, _, _, upper in donors if upper is not None)
    sections = {}
    for index, g, best, _ in donors:
        if best is None:
            continue
        section = Slice(projected_words(g, d)[0])
        section_words = set(section.points((0, 0), cap))
        assert all(evaluate(f, omega, p) == 0 for f in section_words)
        sections[index] = section_words
        print(
            {
                "row": index,
                "section_rank": len(section.ball.rows),
                "section_counts": dict(
                    sorted(Counter(map(energy, section_words)).items())
                ),
                "section_nodes": section.ball.nodes,
            }
        )

    full_ball = AffineBall(native_basis(n, p, omega))
    words = set(full_ball.points([0] * n, cap))
    shell_counts = Counter(map(energy, words))
    mu = min(cost for cost in shell_counts if cost)
    minima = {f for f in words if energy(f) == mu}
    assert all(evaluate(f, omega, p) == 0 for f in words)
    assert (mu, cap) == ((3, 3) if p == 97 else (4, 4))
    print(
        {
            "shell_counts": dict(sorted(shell_counts.items())),
            "enumeration_nodes": full_ball.nodes,
        }
    )
    for index, g, best, _ in donors:
        if best is None:
            continue
        maps = projected_words(g, d)
        counts = Counter()
        zero_constant = set()
        for f in minima:
            nonzero = [any(dot(f, col) for col in zip(*M)) for M in maps]
            if not nonzero[0]:
                zero_constant.add(f)
            counts[sum(nonzero)] += 1
        limit = int(best[0].upper().floor().unique_fmpz())
        assert max(counts) <= limit < d
        assert len(zero_constant) * d == sum((d - s) * c for s, c in counts.items())
        assert sections[index] == zero_constant | {(0,) * n}
        assert counts == ({3: 64} if p == 97 else {1: 32, 2: 64})
        print(
            {
                "row": index,
                "nonzero_bound": limit,
                "occupied_slot_hist": dict(sorted(counts.items())),
                "zero_constant": len(zero_constant),
                "all_minima": len(minima),
            }
        )


def quartic_fold():
    n, p, omega, d = 16, 577, 33, 4
    m = n // d
    native = native_basis(n, p, omega)
    cap = min(map(energy, reduce_rows(native, 0.99)))
    g = complement_basis(n, p, omega, d)[0]
    assert content_index(g, d) == 1 and evaluate(g, omega, p)
    # Compare G*P with J*R, where J is the lower native ideal at omega^d.
    # Slotwise inclusion and the determinant check certify equality integrally.
    image = fmpz_mat(native) * fmpz_mat(list(rotations(g)))
    theta = pow(omega, d, p)
    assert all(
        evaluate(row[i::d], theta, p) == 0 for row in image.tolist() for i in range(d)
    )
    assert abs(image.det()) == p**d

    mods = [abs(value) ** 2 for value in field_values(g)]
    maxima = [reduce(arb.max, mods[s::m]) for s in range(m)]
    norm_price = cap * arb(prod(maxima)).root(m) / arb(p * p).root(m)
    assert norm_price > d
    passing = {}
    tests = 0
    for mark in short_marks(n):
        if len(mark) > 2:
            break
        tests += 1
        t = [0] * n
        for site, sign in mark:
            t[site] = sign
        energies = [
            abs(value) ** 2 / modulus for value, modulus in zip(field_values(t), mods)
        ]
        kappa = reduce(arb.max, (maxima[s] * sum(energies[s::m]) / d for s in range(m)))
        if kappa < d:
            passing[mark] = kappa
        else:
            assert kappa > d
    assert tests == 31 and set(passing) == {((0, 1), (5, -1)), ((0, 1), (11, 1))}
    # These two marks are signed rotations of each other.
    chosen = next(iter(passing))
    kappa = passing[chosen]
    maps = projected_words(g, d)
    section = Slice(maps[0])
    zero_words = set(section.points([0] * m, cap))
    independent = AffineBall(native)
    words = set(independent.points([0] * n, cap))
    assert all(evaluate(f, omega, p) == 0 for f in words | zero_words)
    assert Counter(map(energy, words)) == {0: 1, 4: 96} and cap == 4
    minima = [f for f in words if energy(f) == cap]
    supports = [[any(dot(f, col) for col in zip(*A)) for A in maps] for f in minima]
    assert zero_words == {(0,) * n} | {
        f for f, occupied in zip(minima, supports) if not occupied[0]
    }
    hist = Counter(sum(occupied) for occupied in supports)
    bound = int(kappa.upper().floor().unique_fmpz())
    assert max(hist) <= bound < d and len(zero_words) == 49
    print(
        {
            "p": p,
            "omega": omega,
            "d": d,
            "row": 1,
            "delta": 1,
            "cap": cap,
            "norm_price": str(norm_price),
            "normalized_trials": tests,
            "passing": {str(t): str(v) for t, v in passing.items()},
            "nonzero_bound": bound,
            "occupied_slot_hist": dict(sorted(hist.items())),
            "zero_constant": len(zero_words) - 1,
            "all_minima": len(minima),
            "section_rank": len(section.ball.rows),
            "section_nodes": section.ball.nodes,
            "enumeration_nodes": independent.nodes,
        }
    )


if __name__ == "__main__":
    ctx.prec = 160
    replay(97, next(w for w in range(1, 97) if pow(w, 16, 97) == 96))
    replay(577, 33)
    quartic_fold()
