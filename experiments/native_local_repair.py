"""Certify when a conductor reading lifts to P on a charged physical parity sector."""

from collections import Counter
from functools import reduce
from itertools import product

from flint import arb, ctx, fmpq_mat, fmpz_mat
from native_syndrome_spectral_cut import (
    AffineBall,
    complement_basis,
    dot,
    energy,
    evaluate,
    field_values,
    matrix_rows,
    native_basis,
    projected_words,
    reduce_rows,
    times_x,
)


def sector(native, parities):
    """Intersect P with two parity rows. Track an actual base and all differences."""
    n = len(native)
    rows = [v.copy() for v in native]
    base = [0] * n
    for lane, target in enumerate(parities):
        pivot = next(i for i, v in enumerate(rows) if sum(v[lane::2]) % 2)
        step = rows[pivot]
        if sum(base[lane::2]) % 2 != target:
            base = [a + b for a, b in zip(base, step)]
        rows = [
            [2 * a for a in v]
            if i == pivot
            else [a - b for a, b in zip(v, step)]
            if sum(v[lane::2]) % 2
            else v
            for i, v in enumerate(rows)
        ]
    assert abs(fmpz_mat(rows).det()) == 4 * abs(fmpz_mat(native).det())
    return base, rows


def integral(matrix):
    return all(x.denominator == 1 for row in matrix.tolist() for x in row)


def zero_section(base, rows, reading):
    """Exact row-HNF solution of the original affine system c_k=0."""
    W = fmpz_mat(rows)
    A = W * reading
    H, T = A.hnf(transform=True)
    m = reading.ncols()
    assert A.rank() == m
    top = fmpz_mat(matrix_rows(H)[:m])
    target = -(fmpz_mat([base]) * reading)
    z = target * top.inv()
    if not integral(z):
        return None
    physical = matrix_rows(T * W)
    back = fmpz_mat(matrix_rows(z)) * fmpz_mat(physical[:m])
    shift = [a + b for a, b in zip(base, matrix_rows(back)[0])]
    return shift, physical[m:]


def run():
    n, p, omega, d = 8, 3217, 279, 4
    m = n // d
    ctx.prec = 160
    native = native_basis(n, p, omega)
    P = fmpz_mat(native)
    budget = min(map(energy, reduce_rows(native, 0.99)))
    g = complement_basis(n, p, omega, d)[2]
    powers = [g]
    for _ in range(n - 1):
        powers.append(times_x(powers[-1]))
    GP = P * fmpz_mat(powers)
    embed = fmpq_mat([[int(i == d * j) for i in range(n)] for j in range(m)])
    maps = list(map(fmpz_mat, projected_words(g, d)))
    transforms = [A * embed * GP.inv() for A in maps]

    magnitudes = [abs(z) ** 2 for z in field_values(g)]
    caps = [reduce(arb.max, magnitudes[j::m]) for j in range(m)]
    ratios = [caps[j] * sum(1 / a for a in magnitudes[j::m]) / d for j in range(m)]
    assert all(r < 2 for r in ratios)
    assert all(not integral(P * T) for T in transforms)

    output = set()
    totals = Counter()
    report = []
    for parity in product((0, 1), repeat=2):
        base, rows = sector(native, parity)
        assert evaluate(base, omega, p) == 0 and all(
            evaluate(v, omega, p) == 0 for v in rows
        )
        good = [
            k
            for k, T in enumerate(transforms)
            if integral(fmpz_mat([base]) * T) and integral(fmpz_mat(rows) * T)
        ]
        expected = [k for k in range(d) if parity[1 - k % 2] == 0]
        assert good == expected
        if len(good) >= 2:
            # A same-parity pair k,k+2 passes the reciprocal threshold. X^2
            # exchanges these maps up to Y and preserves both sector parities.
            k = good[0]
            assert (k + 2) % d in good
            active = zero_section(base, rows, maps[k])
        else:
            k = None
            active = base, rows
        hits = []
        nodes = 0
        if active is not None:
            shift, kernel = active
            search = AffineBall(kernel)
            hits = list(search.points(shift, budget))
            nodes = search.nodes
            assert all(evaluate(v, omega, p) == 0 for v in hits)
            assert all(
                tuple(sum(v[i::2]) % 2 for i in range(2)) == parity for v in hits
            )
        for f in hits:
            v = f
            for _ in range(n):
                output.add(tuple(v))
                v = times_x(times_x(v))
        totals["nodes"] += nodes
        report.append(
            (parity, good, k, len(active[1]) if active else 0, nodes, len(hits))
        )

    first = min(energy(f) for f in output if any(f))
    found = {f for f in output if energy(f) == first}
    independent = AffineBall(native)
    truth = list(independent.points([0] * n, budget))
    assert {f for f in truth if energy(f) == first} == found
    histogram = Counter(map(energy, truth))
    assert histogram == {0: 1, 11: 16} and budget == first
    child_labels = {evaluate(f[::2], pow(omega, 2, p), p) for f in found}
    assert len(child_labels) == 16
    for lane, example in enumerate(
        ((0, 3, 1, -2, -3, 0, 0, 0), (-2, 1, 2, -1, -3, -2, 0, 0))
    ):
        assert energy(example) == 23 and evaluate(example, omega, p) == 0
        assert sum(example[::2]) % 2 == lane and sum(example[1::2]) % 2 == 1 - lane
        assert all(any(dot(example, col) for col in zip(*matrix_rows(A))) for A in maps)
    print(
        {
            "input": (n, p, omega),
            "donor": g,
            "kappa": round(float(max(ratios)), 8),
            "cap": budget,
            "minimum": first,
            "minimum_words": len(found),
            "sections": report,
            "section_nodes": totals["nodes"],
            "full_native_nodes": independent.nodes,
            "raw_even_child_labels": len(child_labels),
        }
    )


if __name__ == "__main__":
    run()
