"""Exact HNF search for every small residual profile on a Boolean switch cube."""

from collections import Counter
from itertools import combinations, product
from random import Random

from flint import fmpz_mat


def rows(matrix):
    return tuple(tuple(map(int, row)) for row in matrix.tolist())


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def canonical(offset, basis):
    basis = basis.hnf()
    coefficients = (offset * basis.inv()).tolist()[0]
    floors = [int(x.numerator) // int(x.denominator) for x in coefficients]
    return rows(offset - fmpz_mat([floors]) * basis)[0], rows(basis)


def restrict(form, cell, q):
    const, *a = form
    base, basis = cell
    return ((const + dot(a, base)) % q, *(dot(a, v) % q for v in basis))


def intersection(cell, difference, q):
    # In coordinates offset + z*basis, solve (difference[1:],q).(z,t)=-difference[0].
    base, basis = cell
    d = len(base)
    coefficients = fmpz_mat([[v] for v in (*difference[1:], q)])
    hnf, transform = coefficients.hnf(transform=True)
    divisor = int(hnf[0, 0])
    if difference[0] % divisor:
        return None
    particular = [-difference[0] // divisor * int(transform[0, j]) for j in range(d)]
    kernel = fmpz_mat(
        [[int(transform[i, j]) for j in range(d)] for i in range(1, d + 1)]
    )
    lattice = fmpz_mat(basis)
    child = canonical(
        fmpz_mat([base]) + fmpz_mat([particular]) * lattice, kernel * lattice
    )
    assert abs(fmpz_mat(child[1]).det()) == abs(lattice.det()) * (q // divisor)
    return child


def learn(switches, d, p, h, cap):
    q = p**h
    seen = set()
    stats = Counter()
    leaves = {}
    zero = (0,) * (d + 1)

    def visit(cell, depth):
        assert depth <= h * d
        if cell in seen:
            return
        seen.add(cell)
        stats["cells"] += 1
        stats["depth"] = max(stats["depth"], depth)
        states = {zero: zero}
        for switch in switches:
            for form in tuple(states.values()):
                new = tuple((x + y) % q for x, y in zip(form, switch))
                states.setdefault(restrict(new, cell, q), new)
                if len(states) > cap:
                    break
            if len(states) <= cap:
                continue
            for a, b in combinations(states, 2):
                stats["pairs"] += 1
                diff = tuple((x - y) % q for x, y in zip(a, b))
                child = intersection(cell, diff, q)
                if child is None:
                    stats["inconsistent"] += 1
                    continue
                assert abs(fmpz_mat(child[1]).det()) >= p * abs(fmpz_mat(cell[1]).det())
                visit(child, depth + 1)
            return
        leaves[cell] = tuple(states.values())

    identity = fmpz_mat([[int(i == j) for j in range(d)] for i in range(d)])
    visit(((0,) * d, rows(identity)), 0)
    return leaves, stats


def residual(form, point, q):
    return (form[0] + dot(form[1:], point)) % q


def audit(switches, d, p, h, cap):
    q = p**h
    leaves, stats = learn(switches, d, p, h, cap)
    covered = {}
    for (base, basis), forms in leaves.items():
        # Independent finite subgroup generation, solely for post-search verification.
        subgroup = {(0,) * d}
        for row in basis:
            new = set()
            for j in range(q):
                new.update(
                    tuple((a + j * b) % q for a, b in zip(x, row)) for x in subgroup
                )
            subgroup = new
        assert len(subgroup) * abs(fmpz_mat(basis).det()) == q**d
        for x in subgroup:
            point = tuple((a + b) % q for a, b in zip(x, base))
            result = {residual(form, point, q) for form in forms}
            assert covered.setdefault(point, result) == result
    for point in product(range(q), repeat=d):
        values = {0}
        for form in switches:
            step = residual(form, point, q)
            values |= {(x + step) % q for x in values}
            if len(values) > cap:
                break
        assert covered.get(point) == (values if len(values) <= cap else None)
    stats["points"] = q**d
    stats["qualifying"] = len(covered)
    stats["leaves"] = len(leaves)
    return stats, covered


def native_pair():
    p, h, omega = 17, 2, 3
    q = p**h
    root = next(v for v in range(omega, q, p) if pow(v, 8, q) == q - 1)
    theta = root**2 % q
    off = theta**3 % q

    # Original switches 1 and 1+X*b(X^2) in degree 8. The second
    # lane vanishes at both sites mod 17, and supplies a digit mod 289.
    def b(t):
        return (t - theta % p) * (t - off % p) % q

    determinant = b(off)
    assert determinant % p == 0 and determinant and b(theta) % p == 0
    switches = [(1, -1, 0), ((1 + root * b(theta)) % q, -1, -determinant)]
    stats, covered = audit(switches, 2, p, h, 1)
    digit = root * (b(theta) // p) * pow(determinant // p, -1, p) % p
    assert set(covered) == {(1, digit + p * j) for j in range(p)}
    print(
        dict(
            native_p=p,
            lifted_root=root,
            native_lower=theta,
            other_lower=off,
            determinant=determinant,
            recovered_second_digit=digit,
            **stats,
        )
    )


def main():
    rng = Random(83477)
    for p, h in ((3, 3), (5, 2)):
        d, q = 2, p**h
        offset = (1, p + 2)
        singular = []
        for i in range(d):
            for j in reversed(range(h)):
                a = [p**j if k == i else 0 for k in range(d)]
                singular.append((-dot(a, offset), *a))
        stats, covered = audit(singular, d, p, h, 1)
        assert set(covered) == {offset} and stats["depth"] == d * h
        print(dict(p=p, h=h, case="full_depth", **stats))
        totals = Counter()
        for trial in range(8):
            cap = 2 + trial % 2
            switches = []
            for j in range(4):
                a = [rng.randrange(q) for _ in range(d)]
                if j % 2 == 0:
                    a = [p * x % q for x in a]
                switches.append((-dot(a, offset) + (p ** (h - 1) if j == 0 else 0), *a))
            part, covered = audit(switches, d, p, h, cap)
            assert offset in covered
            totals.update(
                {name: number for name, number in part.items() if name != "depth"}
            )
        print(dict(p=p, h=h, case="eight_singular_cubes", **totals))
    native_pair()


if __name__ == "__main__":
    main()
