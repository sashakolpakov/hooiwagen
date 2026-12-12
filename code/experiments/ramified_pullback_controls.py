"""Public delayed-grade controls; construction and references are separate.

These retrospective examples are proved in CONDUCTOR_SQUARE_ROOT_LIFTS.md.
The selector receives only controls(), never the analytic shell references().
"""
from flint import fmpz_mat
from conductor_partner_depth import binary_product, pair_search


def identity(d):
    return fmpz_mat(d, d, [int(i == j) for i in range(d) for j in range(d)])


def rows(a):
    return [[int(a[i, j]) for j in range(a.ncols())] for i in range(a.nrows())]


def diagonal(a, b):
    n, m = a.nrows(), b.nrows()
    c = fmpz_mat(n + m, n + m)
    for i in range(n):
        for j in range(n):
            c[i, j] = a[i, j]
    for i in range(m):
        for j in range(m):
            c[n + i, n + j] = b[i, j]
    return c


def matrices(m):
    assert m in (4, 8)
    h = m // 2
    eta = fmpz_mat(m, m)
    eta[0, m - 1] = -1
    for j in range(m - 1):
        eta[j + 1, j] = 1
    one = identity(m)
    left, right = one - eta, one + eta
    w = diagonal(m * m * left.transpose() * left + one,
                 m * m * right.transpose() * right + one)
    f = fmpz_mat(2 * m, 2 * m)
    shear = (one + eta) ** (m - h + 1)
    inv = -(eta ** (m - 1))
    for i in range(m):
        for j in range(m):
            f[i, j] = shear[i, j] % 2
            f[m + i, m + j] = shear[i, j] % 2
            f[i, m + j] = inv[i, j] % 2
            f[m + i, j] = int(i == j)
    size = 2 * m
    b = fmpz_mat(2 * size, 2 * size)
    ambient_action = fmpz_mat(2 * size, 2 * size)
    scalar = diagonal(eta, eta)
    for i in range(size):
        b[i, i] = 1
        b[size + i, size + i] = 2
        ambient_action[size + i, i] = 1
        for j in range(size):
            b[size + i, j] = f[i, j]
            ambient_action[i, size + j] = scalar[i, j]
    gram = b.transpose() * diagonal(w, w) * b
    action, den = (b.inv() * ambient_action * b).numer_denom()
    assert den == 1
    assert action ** (2 * m) == -identity(4 * m)
    assert action.transpose() * gram * action == gram
    assert abs(b.det()) == 2 ** (2 * m)
    return gram, action, b, f, w, eta


def controls():
    result = []
    for m in (4, 8):
        gram, action, *_ = matrices(m)
        result.append({"id": f"delayed-grade-{m // 2}",
                       "G": rows(gram), "J": rows(action)})
    return result


def references():
    result = []
    for m in (4, 8):
        gram, action, b, f, w, eta = matrices(m)
        h = m // 2
        shear = 1
        for _ in range(m - h + 1):
            shear = binary_product(shear, 3, m)
        energy = 2 * (2 * m * m + h)
        best, winning, grades = pair_search(m, (-1, 1), shear, energy)
        assert best == energy and winning == {energy // 2}
        assert sorted(g for g in grades if g <= energy // 2) == list(
            range(2 * m * m + 1, 2 * m * m + h + 1))
        cloud = set()
        for track in (0, 1):
            v = fmpz_mat(m, 1, [((-1) ** (track * j)) if j < h else 0
                                for j in range(m)])
            for _ in range(2 * m):
                word = [0] * (2 * m)
                word[track * m:(track + 1) * m] = [int(v[j, 0]) for j in range(m)]
                cloud.add(tuple(word))
                v = eta * v
        shell = set()
        inverse = b.inv()
        for x in sorted(cloud):
            fx = f * fmpz_mat(2 * m, 1, x)
            for y in sorted(cloud):
                if any((y[j] - fx[j, 0]) % 2 for j in range(2 * m)):
                    continue
                vec, den = (inverse * fmpz_mat(4 * m, 1, x + y)).numer_denom()
                assert den == 1 and int((vec.transpose() * gram * vec)[0, 0]) == energy
                shell.add(tuple(int(vec[j, 0]) for j in range(4 * m)))
        assert shell
        for x in shell:
            rotated = action * fmpz_mat(4 * m, 1, x)
            assert tuple(int(rotated[j, 0]) for j in range(4 * m)) in shell
        result.append({"id": f"delayed-grade-{h}", "minimum": energy,
                       "minima": sorted(shell), "winning_child_grade": h,
                       "reference_method": "published interval classification; exhaustive residue join",
                       "projected_child_minimum": 2 * m * m + 1,
                       "winning_component_energy": energy // 2})
    return result


if __name__ == "__main__":
    import json
    print(json.dumps([{"id": r["id"], "minimum": r["minimum"],
                       "shell_size": len(r["minima"]),
                       "winning_child_grade": r["winning_child_grade"]}
                      for r in references()], indent=2))
