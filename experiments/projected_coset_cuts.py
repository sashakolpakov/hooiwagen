"""Re-round the difference of two visited affine projections in a native prefix lattice."""

from collections import Counter, defaultdict
from fractions import Fraction

from affine_carry_geometry import centered_integers, rational_interval
from congruence_dither_anchors import dot, energy, native_rows
from flint import fmpz_mat
from modular_light_bridge import ModularKernel


def orthogonalize(rows):
    orthogonal, squares = [], []
    for row in rows:
        coefficients = [
            dot(row, q) / s for q, s in zip(orthogonal, squares, strict=True)
        ]
        vector = tuple(
            Fraction(x)
            - sum(c * q[j] for c, q in zip(coefficients, orthogonal, strict=True))
            for j, x in enumerate(row)
        )
        orthogonal.append(vector)
        squares.append(energy(vector))
    return orthogonal, squares


def combination(coefficients, rows):
    return tuple(dot(coefficients, col) for col in zip(*rows, strict=True))


class PrefixKernel:
    def __init__(self, rows, raw, prime):
        residues = [dot(row, raw) % prime for row in rows]
        self.align = None
        if any(residues):
            hnf, transform = fmpz_mat([[a] for a in (*residues, -prime)]).hnf(
                transform=True
            )
            assert hnf[0, 0] == 1
            coordinates = [tuple(map(int, row[:-1])) for row in transform.tolist()]
            self.align = combination(coordinates[0], rows)
            assert dot(raw, self.align) % prime == 1
            native = [combination(z, rows) for z in coordinates[1:]]
        else:
            native = rows
        if native:
            matrix = fmpz_mat(native).lll(delta=0.99, eta=0.51, gram="exact")
            self.basis = [tuple(map(int, row)) for row in matrix.tolist()]
        else:
            self.basis = []
        assert all(dot(row, raw) % prime == 0 for row in self.basis)
        self.orthogonal, self.squares = orthogonalize(self.basis)
        self.cover = sum(self.squares) / 4 if self.squares else Fraction(0)

    def reduce_difference(self, difference, raw, prime):
        residue = dot(raw, difference) % prime
        if residue:
            assert self.align is not None
            difference = tuple(
                a - residue * u for a, u in zip(difference, self.align, strict=True)
            )
        for row, orth, square in reversed(
            list(zip(self.basis, self.orthogonal, self.squares, strict=True))
        ):
            shift = round(dot(difference, orth) / square)
            difference = tuple(
                a - shift * z for a, z in zip(difference, row, strict=True)
            )
        return difference


def prepare_prefixes(kernel, prime):
    return [
        PrefixKernel(kernel.basis[:d], kernel.row, prime)
        for d in range(len(kernel.basis))
    ]


def projected_cut(kernel, residue, budget, target, prime, node_cap, prefix=None):
    if residue % kernel.divisor:
        return None, Counter()
    rows, orthogonal, squares = kernel.basis, kernel.gs, kernel.norms
    dimension = len(rows)
    if prefix is None:
        prefix = prepare_prefixes(kernel, prime)
    origin = tuple(x * (residue // kernel.divisor) for x in kernel.lift)
    for row, orth, square in reversed(
        list(zip(rows, orthogonal, squares, strict=True))
    ):
        shift = round(dot(origin, orth) / square)
        origin = tuple(a - shift * b for a, b in zip(origin, row, strict=True))
    starts = [dot(origin, v) / s for v, s in zip(orthogonal, squares, strict=True)]
    coords = [0] * dimension
    seen = [defaultdict(list) for _ in prefix]
    stats = Counter(nodes=0)

    def center(i, coefficients):
        return -starts[i] - sum(
            kernel.mu[j][i] * coefficients[j] for j in range(i + 1, dimension)
        )

    def visit(d, remaining):
        if stats["nodes"] >= node_cap:
            return None
        stats["nodes"] += 1
        if d < dimension and prefix[d].cover < target:
            plan = prefix[d]
            completed = coords.copy()
            for i in reversed(range(d)):
                completed[i] = round(center(i, completed))
            word = tuple(
                a + b for a, b in zip(origin, combination(completed, rows), strict=True)
            )
            projection = tuple(dot(word, v) for v in orthogonal[d:])
            bucket = 0 if plan.align is not None else dot(kernel.row, word) % prime
            stats["compared_nodes"] += 1
            for old_projection, previous in seen[d][bucket]:
                separation = sum(
                    (a - b) ** 2 / s
                    for a, b, s in zip(
                        projection, old_projection, squares[d:], strict=True
                    )
                )
                stats["projection_tests"] += 1
                if separation + plan.cover > target:
                    continue
                raw_difference = tuple(
                    a - b for a, b in zip(word, previous, strict=True)
                )
                reduced = plan.reduce_difference(raw_difference, kernel.row, prime)
                assert dot(kernel.row, reduced) % prime == 0
                assert all(
                    dot(reduced, v) == dot(raw_difference, v) for v in orthogonal[d:]
                )
                assert 0 < energy(reduced) <= separation + plan.cover <= target
                stats["unassigned"] = d
                stats["reduced_energy"] = energy(reduced)
                stats["projection_energy"] = separation
                stats["prefix_cover"] = plan.cover
                stats["first_padding"] = energy(previous)
                stats["second_padding"] = energy(word)
                stats["prefix_can_align"] = int(plan.align is not None)
                stats["original_residues"] = (
                    dot(kernel.row, previous) % prime,
                    dot(kernel.row, word) % prime,
                )
                return reduced
            seen[d][bucket].append((projection, word))
        if not d:
            stats["exact_leaves"] += 1
            return None
        i = d - 1
        middle = center(i, coords)
        low, high = rational_interval(middle, remaining / squares[i])
        for value in centered_integers(low, high, middle.numerator, middle.denominator):
            coords[i] = value
            result = visit(i, remaining - squares[i] * (value - middle) ** 2)
            if result is not None:
                return result
            if stats["nodes"] >= node_cap:
                break
        return None

    return visit(dimension, Fraction(budget)), stats


def replay(n, prime, root, modulus, trial_slack, require_alignment=False, budgets=None):
    powers = [pow(root, i, prime) for i in range(n)]
    raw = [(a + prime // 2) % prime - prime // 2 for a in powers]
    upper = min(map(energy, native_rows(prime, powers)))
    kernel = ModularKernel(raw, modulus)
    prefix = prepare_prefixes(kernel, prime)
    target = upper + trial_slack
    paid = Counter()
    for budget in range(1, target // 2 + 1) if budgets is None else budgets:
        for residue in range(modulus):
            word, stats = projected_cut(
                kernel, residue, budget, target, prime, 100, prefix
            )
            paid["cosets"] += 1
            paid["nodes"] += stats["nodes"]
            if word is not None and stats["unassigned"]:
                assert 0 < energy(word) <= upper and dot(powers, word) % prime == 0
                if require_alignment:
                    a, b = stats["original_residues"]
                    assert stats["prefix_can_align"] and a != b
                else:
                    assert 2 * (budget + stats["prefix_cover"]) > target
                print(
                    f"n={n} p={prime} m={modulus} lll={upper} target={target} budget={budget} residue={residue}"
                )
                print(f"  {dict(stats)} word={word} paid={dict(paid)}")
                return stats
    raise AssertionError("no interior witness at the diagnostic trial cap")


if __name__ == "__main__":
    replay(4, 17, 2, 17, 1)
    replay(4, 17, 2, 2, 5, require_alignment=True)
    replay(16, 641, 160, 641, 0, budgets=(2,))
