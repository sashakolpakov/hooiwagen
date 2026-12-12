"""Exact half-edge indices and distinct affordable labels. Requires python-flint."""
from itertools import combinations, product
import json
from flint import fmpz, fmpz_mat, nmod_mat


def rotate(v):
    return [-v[-1], *v[:-1]]


def conjugate(v):
    return [v[0], *[-c for c in v[:0:-1]]]


def multiply(a, b):
    out = [0] * len(a)
    u = list(a)
    for c in b:
        for j, x in enumerate(u):
            out[j] += c * x
        u = rotate(u)
    return out


def integer_matrix(rational):
    numerator, denominator = rational.numer_denom()
    assert denominator == 1
    return numerator


def projected_basis(rows):
    # Full-rank projection in the m-dimensional coefficient coordinates.
    hnf = fmpz_mat(rows).hnf()
    nonzero = [r for r in hnf.tolist() if any(r)]
    assert len(nonzero) == hnf.ncols()
    return fmpz_mat(nonzero)


def product_basis(left, right):
    z = [0] * left.ncols()
    return fmpz_mat([r + z for r in left.tolist()] + [z + r for r in right.tolist()])


def residual_fiber_dimension(relative, basis, rho, p):
    # In coordinates of the independent projection ideals impose AL, p and Y-rho.
    m = basis.ncols() // 2
    rotated = fmpz_mat([rotate(v[:m]) + rotate(v[m:]) for v in basis.tolist()])
    action = integer_matrix(rotated * basis.inv())
    rows = relative.tolist() + [[int(action[i, j]) - (rho if i == j else 0)
                                  for j in range(2 * m)] for i in range(2 * m)]
    return 2 * m - nmod_mat([[int(v) % p for v in r] for r in rows], p).rank()


def index_test(a, b, p, omega):
    m = len(a)
    theta = omega * omega % p
    weights = [pow(theta, i, p) for i in range(m)]
    weights += [omega * j % p for j in weights]
    assert weights[0] == 1
    native_rows = [[p] + [0] * (2 * m - 1)]
    for j in range(1, 2 * m):
        native_rows.append([-weights[j]] + [int(i == j) for i in range(1, 2 * m)])
    native = fmpz_mat(native_rows)
    assert abs(native.det()) == p

    first, second = a[:], [-v for v in conjugate(b)]
    first_column = []
    for _ in range(m):
        first_column.append(first + second)
        first, second = rotate(first), rotate(second)
    first, second = b[:], conjugate(a)
    second_column = []
    for _ in range(m):
        second_column.append(first + second)
        first, second = rotate(first), rotate(second)
    ambient = fmpz_mat(first_column + second_column)
    image = native * ambient
    left, right = [projected_basis([v[k:k + m] for v in image.tolist()]) for k in (0, m)]
    d, dbar = [projected_basis([v[k:k + m] for v in ambient.tolist()]) for k in (0, m)]
    nd = abs(d.det())
    assert nd == abs(dbar.det())
    dl, dr = int(abs(left.det()) // nd), int(abs(right.det()) // nd)
    assert abs(left.det()) == dl * nd and abs(right.det()) == dr * nd
    assert dl in (1, p) and dr in (1, p)
    basis = product_basis(left, right)
    relative = integer_matrix(image * basis.inv())
    delta = int(abs(relative.det()))

    h = [x + y for x, y in zip(multiply(a, conjugate(a)), multiply(b, conjugate(b)))]
    mul_h = []
    for _ in range(m):
        mul_h.append(h)
        h = rotate(h)
    nh = abs(fmpz_mat(mul_h).det())
    nc = int(nh // (nd * nd))
    assert nh == abs(ambient.det()) == nd * nd * nc
    assert delta * dl * dr == p * nc
    if any(a) and any(b):
        assert nc >= 2**m
    fiber = residual_fiber_dimension(relative, basis, pow(theta, -1, p), p)
    if dl == dr == p:
        assert nc % (p*p) == 0 and fiber > 0
        assert nc * nc >= 5**m
    if p <= 2**m:
        assert delta >= p
    return dict(projection_indices=[dl, dr], norm_entry_ideal=int(nd),
                norm_normalized_determinant=nc, compatibility_index=delta,
                conjugate_fiber_dimension=fiber)


def main():
    m, p, omega = 16, 257, 81
    assert fmpz(p).is_prime() and pow(omega, 2 * m, p) == p - 1
    theta = omega**2 % p
    one = [1] + [0] * (m - 1)
    zero = [0] * m
    y_minus_theta = [-theta, 1] + [0] * (m - 2)
    c = omega * pow((1 - theta) % p, -1, p) % p
    both_b = [c, -c] + [0] * (m - 2)
    common = [1, 1] + [0] * (m - 2)
    tests = {name: index_test(a, b, p, omega) for name, a, b in (
        ("axis", one, zero),
        ("neither", one, [2] + [0] * (m - 1)),
        ("one", one, [omega] + [0] * (m - 1)),
        ("both", one, both_b),
        ("both_rescaled", common, multiply(common, both_b)),
        ("entry_ideal_at_distinguished_prime", [p] + [0] * (m - 1), y_minus_theta),
    )}
    assert tests["neither"]["projection_indices"] == [1, 1]
    assert tests["one"]["projection_indices"] == [p, 1]
    assert tests["both"]["projection_indices"] == [p, p]
    assert tests["axis"]["compatibility_index"] == p
    assert tests["both_rescaled"]["norm_entry_ideal"] == 2
    assert tests["both_rescaled"]["compatibility_index"] == tests["both"]["compatibility_index"]
    assert tests["entry_ideal_at_distinguished_prime"]["norm_entry_ideal"] == p

    # For A=[[1,2],[-2,1]], the second projection is S with weight 1/5.
    # A^{-1}(0,z)=(-2z/5,z/5). Distinct z mod 5 are therefore inequivalent
    # even modulo AS^2 and hence modulo AL. A native word cannot have energy
    # one or two: +/-omega^i are the 2n distinct nonzero signed powers.
    assert len({s * pow(omega, i, p) % p for i in range(2 * m) for s in (-1, 1)}) == 4 * m
    labels = set()
    for sites in combinations(range(m), 3):
        for signs in product((-1, 1), repeat=3):
            z = [0] * m
            for site, sign in zip(sites, signs):
                z[site] = sign
            # 4*q_proj(0,z)=4*3/5 < 3 <= mu(L).
            assert 4 * sum(v * v for v in z) < 3 * 5
            key = tuple(v % 5 for v in z)
            assert key not in labels
            labels.add(key)
    assert len(labels) == 4480
    print(json.dumps(dict(native=[2*m, p, omega], tests=tests,
                          distinct_labels_below_quarter_minimum=len(labels)), indent=2))


if __name__ == "__main__":
    main()
