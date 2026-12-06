"""Exact small and structured-native checks of sparse reciprocal gauge discovery.

Compute Euler jets of 1/F at a regular point and recover visible residues by
Prony. If FD(X^a) is a scalar times X^v with deg D <= d, every visible
reciprocal residue must lie in {-v+j*a: 0<=j<=d}. The comparisons below
certify fits directly from the physical transfer or explicit small inputs.
"""

from math import comb

from blind_carry_coordinates import digit_jets
from flint import fmpz_mod_poly_ctx


def inverse_jets(values, p):
    if not values[0]:
        return None
    h = pow(values[0], -1, p)
    out = [h]
    for r in range(1, len(values)):
        out.append(
            -h * sum(comb(r, j) * values[j] * out[r - j] for j in range(1, r + 1)) % p
        )
    return out


def unique_solution(rows, width, p):
    mat = [r[:] for r in rows]
    i = 0
    for j in range(width):
        pivot = next((k for k in range(i, len(mat)) if mat[k][j] % p), None)
        if pivot is None:
            return None
        mat[i], mat[pivot] = mat[pivot], mat[i]
        inv = pow(mat[i][j], -1, p)
        mat[i] = [x * inv % p for x in mat[i]]
        for k in range(len(mat)):
            if k != i:
                c = mat[k][j]
                mat[k] = [(a - c * b) % p for a, b in zip(mat[k], mat[i])]
        i += 1
    if any(r[-1] for r in mat[i:]):
        return None
    return [r[-1] for r in mat[:width]]


def visible_nodes(seq, d, p):
    """None certifies that a d+1-sparse spectral fit is impossible at this point."""
    ctx = fmpz_mod_poly_ctx(p)
    assert len(seq) == 2 * (d + 1) and seq[0]
    for k in range(1, d + 2):
        eq = [seq[j : j + k] + [-seq[j + k] % p] for j in range(len(seq) - k)]
        coef = unique_solution(eq, k, p)
        if coef is None:
            continue
        roots = ctx(coef + [1]).roots()
        if len(roots) != k or any(mult != 1 for _, mult in roots):
            return None
        return {int(u) for u, _ in roots}
    return None


def discover(jet, d, p, sample_points):
    if not 1 <= d < p:
        raise ValueError("require 1<=d<p")
    seen = set()
    for x in sample_points:
        seq = inverse_jets(jet(x, 2 * d + 1), p)
        if seq is None:
            continue
        nodes = visible_nodes(seq, d, p)
        if nodes is None:
            return set(), seen
        seen.update(nodes)
        if len(seen) > d + 1:
            return set(), seen
    if len(seen) < 2:
        return None, seen
    u, v = sorted(seen)[:2]
    pairs = set()
    for gap in range(-d, d + 1):
        if gap == 0:
            continue
        a = (v - u) * pow(gap, -1, p) % p
        for j in range(d + 1):
            head = (j * a - u) % p
            if seen <= {(i * a - head) % p for i in range(d + 1)}:
                pairs.add((a, head))
    return pairs, seen


def monomial(exponent, x, order, p):
    value = pow(x, exponent, p)
    return [value * pow(exponent, r, p) % p for r in range(order + 1)]


def controls():
    checks = 0
    for p in [11, 17, 31]:
        for support in [{0, 1}, {1, p - 2}, {2, 6, 10}, {1, 3, 4, 8}]:
            # Supply only reciprocal evaluations of F=1/G. Truth uses the explicit G.
            def jet(x, order, p=p, support=support):
                vals = [
                    sum(col) % p
                    for col in zip(*(monomial(t, x, order, p) for t in support))
                ]
                return inverse_jets(vals, p) if vals[0] else [0] * (order + 1)

            for d in [1, 2, 3]:
                got, _ = discover(jet, d, p, range(1, p))
                actual = {
                    (a, v)
                    for a in range(1, p)
                    for v in range(p)
                    if support <= {(a * j - v) % p for j in range(d + 1)}
                }
                assert got == actual
                checks += (p - 1) * p
    print("small exhaustive (gauge, numerator position) checks", checks)


def native():
    p, n, root, d = 65537, 16, 2, 1
    scale = pow(root, n - 1, p)
    weights = [scale * (1 << i) for i in range(n)]
    # Physical chart e0+{0,1}^n together with the single point e0+2 e_(n-1).
    sites = [[(0, 0), (w, 0)] for w in weights]

    def jet(x, order):
        cube = digit_jets(p, x, order, [[(scale, 0)], *sites], 0)
        extra = monomial(scale + 2 * weights[-1], x, order, p)
        return [(a + b) % p for a, b in zip(cube, extra)]

    pairs, seen = discover(jet, d, p, [3, 5, 7])
    assert seen == {0, p - scale}
    # Independent geometric-series certificate over F_p(X^p).
    # F=X^scale*(1-(X^p)^scale)/(1-X^scale). Thus 1/F has
    # exactly the two displayed residues and both recovered pairs are global.
    assert weights == [scale * pow(root, i, p) for i in range(n)]
    assert 1 + (1 << n) == p
    assert pairs == {(scale, scale), (p - scale, 0)}
    # Independent native physical check. The unscaled raw scores of the cube
    # are [1,p-1], while the extra point has score p and squared energy five.
    witness = [1] + [0] * (n - 2) + [2]
    assert sum(a * a for a in witness) == 5
    assert sum(a * pow(root, i, p) for i, a in enumerate(witness)) == p
    print(
        "native n,p,root",
        n,
        p,
        root,
        "chart size",
        p,
        "scale",
        scale,
        "reciprocal support",
        sorted(seen),
        "(gauge, numerator position)",
        sorted(pairs),
    )
    print("native target from chart", witness, "grade 5")


if __name__ == "__main__":
    controls()
    native()
