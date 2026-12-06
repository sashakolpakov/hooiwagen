"""Native quartic shared-threshold catalogue and squared-residual prefix replay.

Run with python3 experiments/affine_window_mixture.py (NumPy and SciPy).
All fits use the explicitly scanned 80-record native box. All subsequent
weights, phase boundaries, residual masses and state counts are rational.
"""

from collections import Counter
from fractions import Fraction
from itertools import pairwise, product
from math import isqrt

import numpy as np
from scipy.optimize import nnls

P, OMEGA, CAP = 17, 2, 5
FIELD, GAMMA, DEGREE, FOLD = 19, 2, 1, 2
SITES = tuple(range(1, FIELD))
OPTIONS = tuple(range(10))
GUARD_DEGREE, GRID = 7, 10**8


def physical(z):
    # (X-2)z in Z[X]/(X^4+1).
    return tuple(-2 * c + (z[i - 1] if i else -z[-1]) for i, c in enumerate(z))


def key(word):
    return (word[0] + OMEGA * word[1]) % FIELD, (word[2] + OMEGA * word[3]) % FIELD


def norm(word):
    return sum(c * c for c in word)


def is_native(word):
    return sum(c * OMEGA**i for i, c in enumerate(word)) % P == 0


def folded(uv, site):
    u, v = uv
    return (u + v * site) % FIELD, (u + v * site * GAMMA) % FIELD


def matches(uv, slope):
    return (uv[1] - slope * uv[0]) % FIELD == 0


def prepare_box():
    assert pow(OMEGA, 4, P) == P - 1 and pow(GAMMA, 1, FIELD) != 1
    # det(X-2)=17. Every squared row norm of its inverse is 85/289.
    assert Fraction(85, 289) * CAP < 4
    records = []
    for z in product((-1, 0, 1), repeat=4):
        if all(c == 0 for c in z):
            continue
        x = physical(z)
        assert is_native(x)
        uv = key(x)
        hits = tuple(int(matches(uv, k)) for k in OPTIONS)
        records.append((z, norm(x), hits))
    return records


def features(energy, hits):
    # Integer numerators with common denominator 14**GUARD_DEGREE.
    powers = [
        (energy - 14) ** j * 14 ** (GUARD_DEGREE - j) for j in range(GUARD_DEGREE + 1)
    ]
    return [h * a for h in (1, *hits) for a in powers]


def fit(records, grade):
    energies = np.array([e for _, e, _ in records])
    hits = np.array([h for _, _, h in records])
    count = len(SITES)
    payoff = count * ((FOLD + 1) * hits - 2)  # every used direction has h=1
    # Each action puts 14/16 on its option, 1/16 on option zero, 1/16 on skip.
    action_columns = FOLD * DEGREE - (14 * payoff + payoff[:, [0]]) / 16
    denom = 14**GUARD_DEGREE
    guards = np.array([features(e, h) for _, e, h in records], dtype=float) / denom
    guards *= (energies - grade)[:, None]
    one = np.ones(len(records))
    projection = np.linalg.pinv(guards, rcond=1.0e-11)

    def orthogonal_part(columns):
        return columns - guards @ (projection @ columns)

    weights, _ = nnls(orthogonal_part(action_columns), orthogonal_part(-one))
    theta = projection @ (-one - action_columns @ weights)
    weights = [max(0, round(float(v) * GRID)) for v in weights]
    theta = [round(float(v) * GRID) for v in theta]
    b_int = sum(weights)
    xi_num = [14 * w + (b_int if k == 0 else 0) for k, w in enumerate(weights)]
    assert sum(xi_num) == 15 * b_int and min(xi_num) >= 0
    # xi = xi_num/(16*GRID); b=b_int/GRID. This exact evaluation certifies
    # the rounded feasible coefficients regardless of the floating optimizer.
    mass = Counter()
    common = 16 * GRID * denom
    for z, energy, h in records:
        scores = [count * ((FOLD + 1) * flag - 2) for flag in h]
        signed = (
            16 * GRID
            + 16 * b_int * FOLD * DEGREE
            - sum(x * s for x, s in zip(xi_num, scores))
        )
        residual = denom * signed + 16 * (energy - grade) * sum(
            c * value for c, value in zip(theta, features(energy, h))
        )
        for j in range(5):
            mass[z[:j]] += residual * residual
    probabilities = (
        [Fraction(x, 16 * b_int) for x in xi_num]
        if b_int
        else [Fraction(0)] * len(OPTIONS)
    )
    return Fraction(b_int, GRID), probabilities, mass, common * common


def catalogue_schedules(probabilities):
    intervals = []
    endpoints = {Fraction(0), Fraction(1)}
    for site in SITES:
        cumulative = Fraction(0)
        local = []
        order = OPTIONS if site % 2 else reversed(OPTIONS)
        for k in order:
            if probabilities[k]:
                cumulative += probabilities[k]
                endpoints.add(cumulative)
                local.append((cumulative, k))
        local.append((Fraction(1), None))
        intervals.append(local)
    endpoints = sorted(endpoints)
    return [
        (b - a, tuple(next(k for end, k in local if a < end) for local in intervals))
        for a, b in pairwise(endpoints)
    ]


def acquire(schedule, work):
    # Any passing key hits at least one selected line. Enumerating just the
    # written field lines suffices for this d=1 replay.
    used = {k for k in schedule if k is not None}
    candidates = set()
    for k in used:
        for u in range(FIELD):
            candidates.add((u, k * u % FIELD))
            work["line points generated"] += 1
    out = set()
    for uv in candidates:
        score = 0
        for site, k in zip(SITES, schedule):
            if k is not None:
                y0, y1 = folded(uv, site)
                g0, g1 = folded((1, k), site)
                hit = (y0 * g1 - y1 * g0) % FIELD == 0
                assert hit == matches(uv, k)
                score += (FOLD + 1) * hit - 2
                work["folded line checks"] += 1
        if score > FOLD * DEGREE:
            out.add(uv)
    assert len(out) <= FIELD ** (FOLD - 1)
    return out


def price_keys(keys, grade, work):
    out = set()
    rad = isqrt(grade)
    for uv in keys:
        # |Re(a+2b)|,|Im(a+2b)| <= sqrt(5*CAP), hence centering is exact.
        assert 4 * 5 * CAP < FIELD**2
        u, v = ((c + FIELD // 2) % FIELD - FIELD // 2 for c in uv)
        for br, bi in product(range(-rad, rad + 1), repeat=2):
            if br * br + bi * bi > grade:
                continue
            x = u - 2 * br, br, v - 2 * bi, bi
            work["key completions"] += 1
            if norm(x) == grade and is_native(x):
                out.add(x)
    return out


def prefix_search(mass, unit, grade, work):
    live = [()]
    for _ in range(4):
        new = []
        for prefix in live:
            for digit in (-1, 0, 1):
                q = prefix + (digit,)
                work["prefix mass queries"] += 1
                if mass[q] >= unit:
                    new.append(q)
        live = new
        assert len(live) <= mass[()] // unit
    candidates = [physical(z) for z in live]
    work["prefix leaves verified"] += len(candidates)
    return {x for x in candidates if norm(x) == grade and is_native(x)}


def replay():
    records = prepare_box()
    # Price and freeze every model before decoding any catalogue or checking
    # any shell witness. Box traversal is charged explicitly.
    fits = [fit(records, grade) for grade in range(1, CAP + 1)]
    print(
        f"box={len(records)} grades={len(fits)} rows per fit={len(records)} "
        f"guard columns={(GUARD_DEGREE + 1) * (len(OPTIONS) + 1)} actions={len(OPTIONS)} "
        f"exact prefix mass additions={len(records) * 5 * len(fits)}"
    )
    results = []
    for grade, (b, p, mass, unit) in enumerate(fits, 1):
        work = Counter()
        menus = catalogue_schedules(p)
        assert sum(w for w, _ in menus) == 1
        catalogues = [
            (weight, options, acquire(options, work)) for weight, options in menus
        ]
        pooled = set().union(*(keys for _, _, keys in catalogues))
        solved = price_keys(pooled, grade, work)
        exceptions = (
            prefix_search(mass, unit, grade, work) if mass[()] >= unit else set()
        )
        upper = Fraction(-((-mass[()] * 10000) // unit), 10000)
        results.append((p, pooled, solved, exceptions, catalogues, mass))
        print(
            f"grade {grade} b={b} U<={upper} catalogues={len(menus)} pooled_keys={len(pooled)} "
            f"catalogue_words={len(solved)} extra_words={len(exceptions - solved)} work={dict(work)}"
        )
        if b:
            print(
                "  site probabilities",
                {k: str(q) for k, q in enumerate(p) if q},
                "skip",
                1 - sum(p),
            )

    for grade, (p, pooled, solved, exceptions, catalogues, mass) in enumerate(
        results, 1
    ):
        for uv in product(range(FIELD), repeat=2):
            expected = sum(
                len(SITES) * probability * ((FOLD + 1) * matches(uv, k) - 2)
                for k, probability in enumerate(p)
            )
            coupled = sum(
                w
                * sum((FOLD + 1) * matches(uv, k) - 2 for k in options if k is not None)
                for w, options, _ in catalogues
            )
            assert expected == coupled and (expected <= FOLD * DEGREE or uv in pooled)
        truth = {
            x
            for x in product(range(-2, 3), repeat=4)
            if norm(x) == grade and is_native(x)
        }
        assert truth == solved | exceptions
        above = {
            x
            for x in truth
            if sum(
                len(SITES) * probability * ((FOLD + 1) * matches(key(x), k) - 2)
                for k, probability in enumerate(p)
            )
            > FOLD * DEGREE
        }
        assert all(key(x) in pooled for x in above)
        assert truth - solved <= exceptions
        print(
            f"  independent physical audit e={grade}, true={len(truth)}, "
            f"above_expected_threshold={len(above)}, pooled={len(solved)}, prefix_only={len(truth - solved)}"
        )
        if truth:
            # The first branch draws its shared threshold and a uniform padded
            # catalogue index. The second uses the exact F^2 prefix ratios.
            good_keys = {key(x) for x in truth}
            cat_mass = sum(
                w * Fraction(len(keys & good_keys), FIELD) for w, _, keys in catalogues
            )
            sq_mass = Fraction(
                sum(mass[z] for z, _, _ in records if physical(z) in truth), mass[()]
            )
            missed_mass = Fraction(
                sum(mass[z] for z, _, _ in records if physical(z) in truth - solved),
                mass[()],
            )
            lower = lambda value: Fraction(
                value.numerator * 10000 // value.denominator, 10000
            )
            print(
                f"  physical state catalogue success={cat_mass}; F^2 success>={lower(sq_mass)} "
                f"including prefix-only mass>={lower(missed_mass)}; uniform five-grade, "
                f"equal-branch success>={lower((cat_mass + sq_mass) / (2 * CAP))}"
            )
    assert len(results[-1][2]) == 6 and len(results[-1][3] - results[-1][2]) == 2
    print(
        "independent audit tested 625 physical points and all 361 coded keys per grade; minimum 5"
    )


if __name__ == "__main__":
    replay()
