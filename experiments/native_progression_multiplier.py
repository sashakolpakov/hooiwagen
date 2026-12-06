"""Learn a rounded native multiplier from the surviving physical records.

The new multiplier achieves optimal additional rank from each failed panel.
An independent full-menu comparison on the second arm also proves the returned
rank is globally optimal from the empty span. Exhaustive checks are outside
the acquisition algorithm.
"""

import itertools
from collections import Counter
from fractions import Fraction

from flint import fmpz_mat
from native_congruence_subsample import NativeGrade, Summary, basis, center, coordinates
from small_modulus_recovery import bounded_cvp


def finite_span_closure(trial, base):
    """All scales whose rounded row is in the old span. Dimension-small replay."""
    p, q, n = trial.p, trial.q, trial.n
    generators = [[p * q * int(i == j) for j in range(n)] for i in range(n)]
    generators.extend([p * z for z in row] for row in base)
    generators.append([q * z for z in trial.weights])
    rows = [row for row in fmpz_mat(generators).hnf().tolist() if any(row)]
    reduced = fmpz_mat(rows).lll(delta=0.99, gram="exact")
    assert abs(reduced.det()) == p ** (n - 1) * q ** (n - len(base))
    gram = [[int(x) for x in row] for row in (reduced * reduced.transpose()).tolist()]
    vectors, nodes = bounded_cvp(gram, (Fraction(0),) * n, Fraction(n * p * p, 4))
    col = [int(row[0]) for row in reduced.tolist()]
    candidate = {
        sum(a * b for a, b in zip(v, col)) * pow(q, -1, p) % p for v in vectors
    }
    scales = sorted(
        t for t in candidate if t and coordinates(trial.row(t), base, q) is not None
    )
    return scales, nodes, len(vectors)


def observed_residues(trial, base, filters):
    """Price the observed foreign mass with two original labels per small state."""
    q = trial.q
    layer = {(0, (0,) * len(base)): Summary(1, [(0, 0)])}
    transitions = 0
    for i, coefficient in enumerate(trial.weights):
        nxt = {}
        for (energy, key), summary in layer.items():
            for digit in trial.digits:
                grade = energy + digit * digit
                if grade > trial.energy or (i + 1 == trial.n and grade != trial.energy):
                    continue
                address = tuple((s + v[i] * digit) % q for s, v in zip(key, base))
                state = nxt.setdefault((grade, address), Summary(0, []))
                state.extend(
                    summary,
                    coefficient * digit,
                    digit + trial.radius,
                    trial.radix,
                    trial.p,
                )
                transitions += 1
        layer = nxt

    weights, total, unassigned = Counter(), 0, 0
    for (_, key), summary in layer.items():
        if any(
            2 * abs(center(sum(a * b for a, b in zip(c, key)), q)) > trial.energy
            for c in filters
        ):
            continue
        total += summary.count
        if len(summary.records) == 1:
            weights[summary.records[0][0]] += summary.count
        else:
            for residue, _ in summary.records:
                weights[residue] += 1
            unassigned += summary.count - len(summary.records)
    return weights, total, unassigned, transitions


def learn_progression(residues, p, height_cap):
    """If s_i=c_i g for |c_i|<=C, some observed pivot and 1<=delta<=C give ±g."""
    if not residues or not 1 <= height_cap < p // 2:
        raise ValueError("Use nonzero observed residues and a genuine height cap")
    best = None
    trials = 0
    for pivot in sorted(residues):
        inverse = pow(pivot, -1, p)
        for delta in range(1, height_cap + 1):
            trials += 1
            inv_generator = inverse * delta % p
            coeff = tuple(center(s * inv_generator, p) for s in residues)
            height = max(map(abs, coeff))
            if height <= height_cap:
                choice = (height, inv_generator, coeff)
                if best is None or choice < best:
                    best = choice
    return best, trials


def optimal_intervals(p, q, budget, signed_coefficients, weights):
    """Sweep every Bohr mask on one half-period, using exact integer endpoints."""
    if not 0 < 2 * budget < q or p < 3 or not signed_coefficients:
        raise ValueError(
            "Require a nonempty profile and a band of width less than one period"
        )
    stop = p // 2
    radius = p * budget // q
    delta = Counter({1: 0, stop + 1: 0})
    for raw_coefficient, weight in zip(signed_coefficients, weights):
        c = abs(raw_coefficient)
        if not c:
            raise ValueError("Foreign residue with zero coefficient")
        # |cz−jp|<=radius, 1<=z<=stop. Generate wraps, never visit every z.
        for j in range((c * stop + radius) // p + 1):
            left = max(1, -((radius - j * p) // c))
            right = min(stop, (j * p + radius) // c)
            if left <= right:
                delta[left] += weight
                delta[right + 1] -= weight

    levels = sorted(delta)
    mass, segments = 0, []
    for i, j in itertools.pairwise(levels):
        mass += delta[i]
        segments.append((mass, i, j - 1))
    best = min(s[0] for s in segments)
    return best, [(i, j) for count, i, j in segments if count == best], len(segments)


def all_plane_audit(trial, old_scales):
    """Independent small-p audit. Counts all foreign records on every full rank-two span."""
    p, q = trial.p, trial.q

    def grade_words(prefix, energy):
        if len(prefix) == trial.n:
            if energy == 0:
                yield prefix
            return
        for d in trial.digits:
            if d * d <= energy:
                yield from grade_words((*prefix, d), energy - d * d)

    def projective(row):
        lead = next((a for a in row if a), 0)
        if not lead:
            return None
        inv = pow(lead, -1, q)
        return tuple(z * inv % q for z in row)

    words = [x for x in grade_words((), trial.energy) if not trial.check_native(x)]
    everyone = (1 << len(words)) - 1
    by_line, by_scale = {}, {}
    # R(-t)=-R(t) mod q for odd p, so its absolute guard is identical.
    for t in range(1, p // 2 + 1):
        row = trial.row(t)
        mask = sum(
            1 << i
            for i, x in enumerate(words)
            if 2 * abs(center(sum(a * b for a, b in zip(row, x)), q)) <= trial.energy
        )
        line = projective(row)
        by_scale[t] = mask
        if line is not None:
            by_line[line] = by_line.get(line, everyone) & mask
        else:
            assert mask == everyone

    # Group all other lines by their projection modulo a fixed line; a group
    # and the fixed line give exactly one plane, including every dependent guard.
    min_foreign = min(z.bit_count() for z in by_line.values())
    plane_visits = 0
    for fixed, initial in by_line.items():
        pivot = next(i for i, a in enumerate(fixed) if a)
        groups = {}
        for other, mask in by_line.items():
            if fixed != other:
                remainder = tuple(
                    (u - other[pivot] * v) % q for u, v in zip(other, fixed)
                )
                key = projective(remainder)
                groups[key] = groups.get(key, initial) & mask
        plane_visits += len(groups)
        min_foreign = min(min_foreign, *(z.bit_count() for z in groups.values()))

    old = everyone
    for t in old_scales:
        old &= by_scale[min(t, p - t)]
    residues = {
        sum(a * b for a, b in zip(trial.weights, x)) % p
        for i, x in enumerate(words)
        if (old >> i) & 1
    }
    antipodes = [(p // 2) * pow(s, -1, p) % p for s in residues]
    anti_foreign = min((old & by_scale[min(t, p - t)]).bit_count() for t in antipodes)
    return len(by_line), plane_visits, min_foreign, anti_foreign


def first_shell(p, omega, q, pilots_count, height_cap, expected, global_control=False):
    n = 8
    # The baseline locates the first occupied grade from the input. Its final
    # word, panel and count do not enter the renewal. The p401 arm was chosen
    # by inspecting several small split primes and resolutions for an example
    # with unresolved original labels and a strict improvement over antipodes.
    for energy in range(1, 11):
        baseline = NativeGrade(n, p, omega, energy, q, signed=True)
        answer, reference_scales, trace = baseline.adaptive(cap=12)
        assert answer is not None
        if answer[0]:
            break
    trial = NativeGrade(n, p, omega, energy, q, signed=True)
    pending, pilots, _ = trial.adaptive(cap=pilots_count)
    assert pending is None
    old = basis([trial.row(t) for t in pilots], q)
    closure, nodes, lattice_points = finite_span_closure(trial, old)
    filters = [coordinates(trial.row(t), old, q) for t in closure]
    obs, old_total, unassigned, atlas_transitions = observed_residues(
        trial, old, filters
    )
    residues = sorted(set(obs) - {0})
    fit, trials = learn_progression(residues, p, height_cap)
    assert fit is not None
    height, inv_gen, coeff = fit
    weights = [obs[s] for s in residues]
    optimum, intervals, cells = optimal_intervals(p, q, energy, coeff, weights)

    def by_record(t):
        return sum(obs[s] for s in residues if q * abs(center(t * s, p)) <= energy * p)

    single_optimum = min(by_record((p // 2) * pow(s, -1, p) % p) for s in residues)
    checked = []
    for left, _ in intervals:
        # One representative realizes this certified Bohr mask. The actual
        # rounded test may vary within the interval: rerun the full transfer.
        t = inv_gen * left % p
        assert by_record(t) == optimum
        new = basis([*old, trial.row(t)], q)
        guards = [coordinates(trial.row(z), new, q) for z in (*closure, t)]
        survivors, foreign, witness = trial.price(new, guards)
        checked.append((t, survivors))
        if foreign is None:
            break
    else:
        raise AssertionError("Bohr-optimal representatives did not finish this arm")

    assert (
        old_total > survivors
        and trial.check_native(witness)
        and len(new) == len(old) + 1
    )
    # A foreign record survived EVERY old-span row. One additional rank is a
    # lower bound over every possible policy continuing from that span.
    assert any(obs[s] for s in residues) and survivors == answer[0]
    assert (
        energy,
        old_total,
        survivors,
        len(residues),
        unassigned,
        height,
        optimum,
        t,
    ) == expected
    assert (
        len(reference_scales) > len(new)
        and t not in reference_scales
        and p - t not in reference_scales
    )

    # Exhaustive controls below. Acquisition only used bounded pivot coefficients,
    # integer interval endpoints, small-counter transfers and the finite sphere.
    assert closure == [
        s for s in range(1, p) if coordinates(trial.row(s), old, q) is not None
    ]
    returned_bohr = {
        inv_gen * z * sign % p
        for l, r in intervals
        for z in range(l, r + 1)
        for sign in (-1, 1)
    }
    assert optimum == min(by_record(s) for s in range(1, p))
    assert returned_bohr == {s for s in range(1, p) if by_record(s) == optimum}
    print("Native p, grade, original count and word", p, energy, survivors, witness)
    print(
        "Pilot scales and witness-driven baseline populations",
        pilots,
        [s[2] for s in trace],
    )
    print(
        "Full old-span closure, sphere nodes and candidates",
        closure,
        nodes,
        lattice_points,
    )
    print(
        "Failed population, observed foreign residues, unassigned mass, observed native mass",
        old_total,
        len(residues),
        unassigned,
        obs[0],
    )
    print(
        "Fit height, inverse generator, pivot trials, Bohr cells",
        height,
        inv_gen,
        trials,
        cells,
    )
    print(
        "Best observed foreign mass still in Bohr bands over all scales / witness antipodes",
        optimum,
        single_optimum,
    )
    print(
        "Bohr-optimal scale count, actual representatives checked",
        len(returned_bohr),
        checked,
    )
    print(
        "Optimal additional rank, summary transitions, other renewal transfer work",
        len(new) - len(old),
        atlas_transitions,
        dict(trial.work),
    )
    if global_control:
        stats = all_plane_audit(trial, closure)
        assert stats == (200, 35904, 18, 2)
        print(
            "Exhaustive control: lines, plane visits, minimum foreign at rank<=2, "
            "minimum extra foreigners with any actual witness antipode",
            stats,
        )


if __name__ == "__main__":
    first_shell(881, 767, 31, 3, 128, (7, 68, 16, 12, 0, 90, 2, 249))
    first_shell(
        401, 268, 29, 2, 64, (5, 70, 16, 14, 42, 35, 2, 164), global_control=True
    )
