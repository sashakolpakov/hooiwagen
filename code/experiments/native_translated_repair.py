"""Blind affine target acquisition for one native Gaussian donor (python-flint)."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt

from flint import arb, ctx, fmpz_mat
from native_local_repair import integral, sector
from native_syndrome_spectral_cut import (
    AffineBall,
    complement_basis,
    energy,
    evaluate,
    matrix_rows,
    native_basis,
    projected_words,
    reduce_rows,
    times_x,
)


def intersect(base, directions, form, rhs):
    """Return the full integer affine preimage of rhs, or None."""
    image = directions * form
    rank = form.ncols()
    assert image.rank() == rank
    hnf, change = image.hnf(transform=True)
    top = fmpz_mat(matrix_rows(hnf)[:rank])
    coeff = (rhs - base * form) * top.inv()
    if not integral(coeff):
        return None
    lift = matrix_rows(change * directions)
    return (
        base + fmpz_mat(matrix_rows(coeff)) * fmpz_mat(lift[:rank]),
        fmpz_mat(lift[rank:]),
    )


def nearest(offset, basis, target):
    """Exact 2D CVP by a dual-coordinate box around the fractional center."""
    H = fmpz_mat(reduce_rows(matrix_rows(basis.hnf())[:2], 0.99))
    inv = H.inv()
    center = ((target - offset) * inv).tolist()[0]
    center = [Fraction(int(c.numerator), int(c.denominator)) for c in center]
    initial = offset + fmpz_mat([[round(c) for c in center]]) * H
    rad2 = energy(matrix_rows(initial - target)[0])
    ranges = []
    for i, c in enumerate(center):
        col = [inv[j, i] for j in range(2)]
        width2 = rad2 * sum(
            Fraction(int(x.numerator), int(x.denominator)) ** 2 for x in col
        )
        width = isqrt(ceil(width2)) + 1
        ranges.append(range(ceil(c - width), floor(c + width) + 1))
    distances = []
    for a in product(*ranges):
        candidate = offset + fmpz_mat([a]) * H
        distances.append(
            (energy(matrix_rows(candidate - target)[0]), matrix_rows(candidate)[0])
        )
    return min(distances)


def schur_labels(offset, basis, target, gram, remaining):
    """Intersect the image coset with the exact projection of the pinned real ball."""
    H = fmpz_mat(reduce_rows(matrix_rows(basis.hnf())[:2], 0.99))
    center = ((target - offset) * H.inv()).tolist()[0]
    metric = gram.inv()
    dual = (H * metric * H.transpose()).inv()
    ranges = []
    for i, entry in enumerate(center):
        c = Fraction(int(entry.numerator), int(entry.denominator))
        width2 = remaining * dual[i, i]
        width = (
            isqrt(ceil(Fraction(int(width2.numerator), int(width2.denominator)))) + 1
        )
        ranges.append(range(ceil(c - width), floor(c + width) + 1))
    labels = []
    for coordinates in product(*ranges):
        candidate = offset + fmpz_mat([coordinates]) * H
        difference = candidate - target
        if (difference * metric * difference.transpose())[0, 0] <= remaining:
            labels.append(matrix_rows(candidate)[0])
    return labels


def run():
    n, p, omega, d = 8, 3217, 279, 4
    native = native_basis(n, p, omega)
    P = fmpz_mat(native)
    cap = min(map(energy, reduce_rows(native, 0.99)))
    g = complement_basis(n, p, omega, d)[2]
    powers = [g]
    for _ in range(n - 1):
        powers.append(times_x(powers[-1]))
    embedding = fmpz_mat([[int(j == d * i) for j in range(n)] for i in range(2)])
    lift = embedding * fmpz_mat(powers).inv()
    lift_gram = lift * lift.transpose()
    scale = lift_gram[0, 0]
    assert lift_gram == scale * fmpz_mat([[1, 0], [0, 1]])
    maps = list(map(fmpz_mat, projected_words(g, d)))
    stats = Counter()
    outputs = set()
    # For v in P, p divides the nonzero field norm. Parseval and AM-GM give q(v)>=p^(2/n).
    native_lower = arb(p).root(n // 2)
    cap_outputs = set()
    examples = []
    first_schur = None
    certified_charts = []
    for parity in product(range(2), repeat=2):
        base, dirs = sector(native, parity)
        for sites in [(0,), *((0, j) for j in range(1, n))]:
            h = len(sites)
            selector = fmpz_mat([[int(i == j) for j in sites] for i in range(n)])
            for values in product(range(-isqrt(cap), isqrt(cap) + 1), repeat=h):
                remaining = cap - energy(values)
                if remaining < 0:
                    continue
                stats[h, "charts"] += 1
                chart = intersect(
                    fmpz_mat([base]), fmpz_mat(dirs), selector, fmpz_mat([values])
                )
                if chart is None:
                    continue
                origin, kernel = chart
                z = fmpz_mat([[dict(zip(sites, values)).get(i, 0) for i in range(n)]])
                for k, A in enumerate(maps):
                    assert (kernel * A).rank() == 2
                    stats[h, "rows"] += 1
                    repair = A * lift * P.inv()
                    if integral(origin * repair) or not integral(kernel * repair):
                        continue
                    stats[h, "eligible"] += 1
                    dist2, target = nearest(origin * A, kernel * A, z * A)
                    assert any(target)
                    restricted = fmpz_mat(
                        [row for i, row in enumerate(matrix_rows(A)) if i not in sites]
                    )
                    gram = restricted.transpose() * restricted
                    a, b, c = map(int, (gram[0, 0], gram[0, 1], gram[1, 1]))
                    op2 = (a + c + arb((a - c) ** 2 + 4 * b * b).sqrt()) / 2
                    upper = (
                        arb(scale)
                        * (arb(remaining * op2).sqrt() + arb(dist2).sqrt()) ** 2
                    )
                    if not upper < cap:
                        stats[h, "bound_misses"] += 1
                        continue
                    stats[h, "strict"] += 1
                    reduced = intersect(origin, kernel, A, fmpz_mat([target]))
                    assert reduced is not None
                    section, sublattice = reduced
                    assert sublattice.nrows() == kernel.nrows() - 2
                    search = AffineBall(matrix_rows(sublattice))
                    found = list(search.points(matrix_rows(section)[0], cap))
                    certified_charts.append((parity, sites, values, set(found)))
                    stats[h, "section_nodes"] += search.nodes
                    if upper < native_lower:
                        stats[h, "amgm_strict"] += 1
                        stats[h, "amgm_occupied"] += bool(found)
                        cap_outputs.update(found)
                        labels = schur_labels(
                            origin * A, kernel * A, z * A, gram, remaining
                        )
                        assert all(label == target for label in labels)
                        assert not found or labels == [target]
                        stats[h, "amgm_single_image"] += bool(labels)
                        if found and first_schur is None:
                            first_schur = (parity, sites, values, k, labels)
                    if found:
                        stats[h, "occupied"] += 1
                        examples.append(
                            (parity, sites, values, k, target, str(upper), len(found))
                        )
                    outputs.update(found)
    # Independent native enumeration follows the complete blind scan and certifies the trial grade.
    original = {f for f in AffineBall(native).points([0] * n, cap) if any(f)}
    assert cap == 11 and Counter(map(energy, original)) == {11: 16}
    assert (
        outputs
        and outputs <= original
        and all(evaluate(f, omega, p) == 0 for f in outputs)
    )
    for parity, sites, values, found in certified_charts:
        assert found == {
            f
            for f in original
            if tuple(f[i] for i in sites) == values
            and tuple(sum(f[i::2]) % 2 for i in range(2)) == parity
        }
    completed = set()
    for f in outputs:
        for _ in range(2 * n):
            completed.add(tuple(f))
            f = times_x(f)
    assert completed == original
    assert examples
    assert first_schur[:4] == examples[0][:4] and first_schur[4] == [examples[0][4]]
    cap_completed = set()
    for f in cap_outputs:
        for _ in range(2 * n):
            cap_completed.add(tuple(f))
            f = times_x(f)
    assert cap_completed == original
    for h in (1, 2):
        print(
            dict(
                pins=h,
                **{
                    s: stats[h, s]
                    for s in (
                        "charts",
                        "rows",
                        "eligible",
                        "bound_misses",
                        "strict",
                        "occupied",
                        "section_nodes",
                        "amgm_strict",
                        "amgm_occupied",
                        "amgm_single_image",
                    )
                },
            )
        )
    print(
        {
            "cap": cap,
            "native_minima": len(original),
            "minima_in_named_sections": len(outputs),
            "minima_after_rotations": len(completed),
            "first_occupied": examples[0],
            "native_amgm_lower": str(native_lower),
            "amgm_distinct_words": len(cap_outputs),
            "amgm_after_rotations": len(cap_completed),
            "first_schur": first_schur,
        }
    )


if __name__ == "__main__":
    ctx.prec = 160
    run()
