"""Exact small-rank CRT alignment for arbitrary auxiliary profile modules."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, isqrt, lcm, prod

from congruence_dither_anchors import dot, energy, native_rows
from flint import fmpq_mat, fmpz_mat, fmpz_mod_ctx, fmpz_mod_mat
from native_support_sphere import sphere
from planar_crt_raw_alignment import centered


def centered_row(p, root, t, sites):
    return tuple(centered(t * pow(root, j, p), p) for j in sites)


def crt_lattice(p, root, profiles, sites):
    q = prod(modulus for modulus, _, _ in profiles)
    modulus = p * q
    dim = len(sites)
    generators = [[modulus * int(i == j) for j in range(dim)] for i in range(dim)]
    native = q * pow(q, -1, p)
    generators.append([native * pow(root, i, p) for i in sites])
    offset = [0] * dim
    for local, rows, shift in profiles:
        other = modulus // local
        lift = other * pow(other, -1, local)
        generators.extend([[lift * row[j] for j in sites] for row in rows])
        for i, j in enumerate(sites):
            offset[i] += lift * shift[j]
    basis = fmpz_mat(generators).hnf().tolist()[:dim]
    return [list(map(int, row)) for row in basis], tuple(centered(a, modulus) for a in offset)


def reduced(rows):
    return [list(map(int, row)) for row in fmpz_mat(rows).lll(delta=0.75, eta=0.5, gram="exact").tolist()]


def gram_schmidt(rows):
    orthogonal = []
    square = []
    coeff = []
    for row in rows:
        local = [Fraction(dot(row, v), q) for v, q in zip(orthogonal, square)]
        orthogonal.append([x - sum(a * v[i] for a, v in zip(local, orthogonal)) for i, x in enumerate(row)])
        square.append(energy(orthogonal[-1]))
        coeff.append(local)
    return orthogonal, square, coeff


def box_points(basis, offset, cap, gram, work):
    orthogonal, square, coeff = gram
    n, rank = len(offset), len(basis)
    origin = [Fraction(dot(offset, v), q) for v, q in zip(orthogonal, square)]
    remaining = n * cap * cap - energy(offset) + sum(q * a * a for q, a in zip(square, origin))
    variables = [0] * rank

    def visit(j, budget):
        work["box_nodes"] += 1
        if budget < 0:
            return
        if j < 0:
            word = tuple(offset[i] + sum(z * row[i] for z, row in zip(variables, basis)) for i in range(n))
            if all(abs(x) <= cap for x in word):
                yield word
            return
        shift = origin[j] + sum(variables[i] * coeff[i][j] for i in range(j + 1, rank))
        bound = (budget / square[j]) * shift.denominator**2
        radius = isqrt(bound.numerator // bound.denominator)
        lo = -((radius + shift.numerator) // shift.denominator)
        hi = (radius - shift.numerator) // shift.denominator
        for z in range(lo, hi + 1):
            variables[j] = z
            yield from visit(j - 1, budget - square[j] * (z + shift) ** 2)

    yield from visit(rank - 1, remaining)


def intersection(rows, offset, equations):
    outputs = fmpz_mat([[dot(normal, row) for normal, _ in equations] for row in rows])
    hnf, transform = outputs.hnf(transform=True)
    keys = [target - dot(normal, offset) for normal, target in equations]
    transform_rows = (transform * fmpz_mat(rows)).tolist()
    center = list(offset)
    rank = 0
    for row in hnf.tolist():
        column = next((i for i, a in enumerate(row) if a), None)
        if column is None:
            break
        z, residue = divmod(keys[column], int(row[column]))
        if residue:
            return None
        keys = [a - z * int(b) for a, b in zip(keys, row)]
        center = [a + z * int(b) for a, b in zip(center, transform_rows[rank])]
        rank += 1
    if any(keys):
        return None
    basis = [[int(a) for a in row] for row in transform_rows[rank:]]
    assert all(dot(normal, center) == target for normal, target in equations)
    assert all(dot(normal, row) == 0 for row in basis for normal, _ in equations)
    return basis, tuple(center)


def hits(p, root, profiles, sites, profile_rank, work):
    full_rows, full_offset = crt_lattice(p, root, profiles, sites)
    inverse = fmpz_mat(full_rows).inv()
    cap = p // 2
    equations = []
    for local in combinations(sites, profile_rank + 1):
        rows, offset = crt_lattice(p, root, profiles, local)
        basis = reduced(rows)
        gram = gram_schmidt(basis)
        orthogonal, square, _ = gram
        radius_squared = len(local) * cap**2
        work["projections"] += 1
        if square[-1] <= 4 * radius_squared:
            all_t = set()
            for point in box_points(basis, offset, cap, gram, work):
                t = point[0] * pow(root, -local[0], p) % p
                if not t:
                    continue
                raw = centered_row(p, root, t, sites)
                coordinates = fmpz_mat([[a - b for a, b in zip(raw, full_offset)]]) * inverse
                work["full_tests"] += 1
                if all(a.q == 1 for a in coordinates.tolist()[0]):
                    all_t.add(t)
            return sorted(all_t)

        normal = orthogonal[-1]
        last = Fraction(dot(normal, offset), square[-1])
        nearest = (1 - 2 * last) // 2
        if (last + nearest) ** 2 * square[-1] > radius_squared:
            return []
        target = (last + nearest) * square[-1]
        denominator = lcm(target.denominator, *(a.denominator for a in normal))
        row = [0] * len(sites)
        for j, a in zip(local, normal):
            row[sites.index(j)] = int(a * denominator)
        equations.append((row, int(target * denominator)))
        work["thin_projections"] += 1

    section = intersection(full_rows, full_offset, equations)
    if section is None:
        return []
    basis, offset = section
    assert len(basis) <= profile_rank
    work["thin_rank"] = len(basis)
    if basis:
        basis = reduced(basis)
    answer = []
    for raw in box_points(basis, offset, cap, gram_schmidt(basis), work):
        t = raw[0] * pow(root, -sites[0], p) % p
        assert raw == centered_row(p, root, t, sites)
        if t:
            answer.append(t)
    return sorted(answer)


def decode_pair(p, root, field, modes, suppliers, sites, word):
    weight_rows = [centered_row(p, root, t, range(len(word))) for t in suppliers]
    m = fmpz_mod_ctx(field)
    example = fmpz_mod_mat([[row[j] for row in modes] for j in sites[:2]], m)
    amplitude_columns = example.solve(fmpz_mod_mat([[row[j] for row in weight_rows] for j in sites[:2]], m))
    amplitude = amplitude_columns.transpose()
    assert amplitude.det() != 0
    rhs = []
    for row, controls in zip(weight_rows, amplitude.tolist()):
        raw = dot(row, word)
        assert raw % p == 0
        residue = tuple((a - sum(int(b) * c[j] for b, c in zip(controls, modes))) % field for j, a in enumerate(row))
        assert all(residue[j] == 0 for j in sites)
        rhs.append([raw - dot(residue, word)])
    answer = amplitude.solve(fmpz_mod_mat(rhs, m)).tolist()
    assert [int(a[0]) for a in answer] == [dot(row, word) % field for row in modes]


def recurrence(series, max_rank):
    for size in range(1, max_rank + 1):
        first = fmpz_mat([list(series[j : j + size]) for j in range(size)])
        determinant = abs(int(first.det()))
        if not determinant:
            continue
        controls = first.inv() * fmpz_mat([[-series[j + size]] for j in range(size)])
        coeff = [v[0] for v in controls.tolist()]
        if not coeff[0] or any(dot(coeff, series[j : j + size]) + series[j + size]
                               for j in range(len(series) - size)):
            continue
        companion = fmpq_mat([[int(j == i + 1) for j in range(size)] for i in range(size - 1)]
                             + [[-a for a in coeff]])
        m = len(series) - 2 * size + 1
        last = fmpz_mat([list(series[m + j : m + j + size]) for j in range(size)])
        assert companion**m == last * first.inv()
        denominator = lcm(*(int(a.q) for a in coeff))
        primitive = [int(a * denominator) for a in coeff] + [denominator]
        content = gcd(*primitive)
        result = tuple(a // content for a in primitive)
        cap = max(map(abs, series))
        assert max(map(abs, result))**m <= (2**size)**m * (size * factorial(size) * cap**size)**size
        return result
    raise AssertionError("no valid recurrence found")


def sparse_anchor_controls():
    p, root, q = 193, 3, 65537
    sites = tuple(range(5))
    profiles = [(q, (tuple(3**j for j in sites),), (0,) * len(sites))]
    work = Counter()
    assert hits(p, root, profiles, sites, 1, work) == [1, 192] and work["thin_rank"] == 1
    native_relation = recurrence(centered_row(p, root, 1, sites), 1)
    assert native_relation == (-3, 1) and dot(native_relation, (1, root)) % p == 0
    assert recurrence(tuple(2**(10 - j) + 3**j for j in range(11)), 2) == (3, -7, 2)

    p, root, q = 99713, 5096, 17
    sites = tuple(range(6))
    profiles = [(q, tuple(tuple(pow(a, j, q) for j in sites) for a in (3, 10)), (0,) * len(sites))]
    work = Counter()
    multipliers = hits(p, root, profiles, sites, 2, work)
    assert multipliers == [29758, 69955]
    local, _ = crt_lattice(p, root, profiles, sites[:3])
    inverse = fmpz_mat(reduced(local)).inv()
    typed = [centered_row(p, root, multipliers[0], sites[j : j + 3]) for j in range(4)]
    coordinates = [[int(a) for a in row] for row in (fmpz_mat(list(map(list, typed))) * inverse).tolist()]
    relation = [(-1)**i * int(fmpz_mat([row for j, row in enumerate(coordinates) if j != i]).det())
                for i in range(4)]
    primitive = tuple(a // gcd(*relation) for a in relation)
    assert primitive == (-8, 50, 11, 66) and dot(primitive, [pow(root, i, p) for i in range(4)]) % p == 0
    print(f"thin and finite sparse native anchors: {native_relation}, {primitive}")


def main():
    # Unrelated local root pairs, fixed prior to the alignment search.
    n, p, root = 8, 534241, 137611
    sites = (0, 1, 2, 3)
    modes = [(q, tuple(tuple(pow(a, j, q) for j in range(n)) for a in roots), (0,) * n)
             for q, roots in ((17, (3, 10)), (97, (8, 79)))]
    work = Counter()
    witnesses = hits(p, root, modes, sites, 2, work)
    assert witnesses == [21569, 169452, 191021, 343220, 364789, 512672]
    for q, rows, _ in modes:
        context = fmpz_mod_ctx(q)
        acquired = fmpz_mod_mat([centered_row(p, root, t, sites) for t in witnesses], context)
        assert acquired.rank() == 2
        assert fmpz_mod_mat([list(row[:len(sites)]) for row in rows], context).rank() == 2
    native = native_rows(p, [pow(root, i, p) for i in range(n)])
    word = min(native, key=energy)
    below, nodes, aborted = sphere(native, energy(word) - 1, 100_000)
    assert below is None and not aborted
    for field, mode_rows, _ in modes:
        supplier_pair = next(pair for pair in combinations(witnesses, 2) if
                             fmpz_mod_mat([centered_row(p, root, t, sites) for t in pair], fmpz_mod_ctx(field)).rank() == 2)
        decode_pair(p, root, field, mode_rows, supplier_pair, sites, word)
    print(f"mixed CRT roots, native p={p}, all lifts={witnesses}; work={dict(work)}")
    print(f"both local readings verified on energy {energy(word)}, with {nodes} lower-sphere nodes")

    # An affine all-thin control with written profile, unrelated to the modal theorem.
    p, root, q = 193, 3, 65537
    sites = tuple(range(5))
    profiles = [(q, tuple(centered_row(p, root, t, sites) for t in (1, 4)), centered_row(p, root, 7, sites))]
    work = Counter()
    witnesses = hits(p, root, profiles, sites, 2, work)
    assert 7 in witnesses and work["thin_projections"] == 10 and work["thin_rank"] == 2
    full, offset = crt_lattice(p, root, profiles, sites)
    inverse = fmpz_mat(full).inv()
    direct = []
    for t in range(1, p):
        raw = centered_row(p, root, t, sites)
        delta = fmpz_mat([[a - b for a, b in zip(raw, offset)]]) * inverse
        if all(a.q == 1 for a in delta.tolist()[0]):
            direct.append(t)
    assert witnesses == direct
    print(f"affine all-thin control, native p={p}, all lifts={witnesses}; work={dict(work)}")
    sparse_anchor_controls()


if __name__ == "__main__":
    main()
