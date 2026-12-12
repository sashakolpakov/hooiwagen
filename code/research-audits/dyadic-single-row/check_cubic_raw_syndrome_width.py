"""Verify every raw cut and the optimal cubic syndrome tree in degree eight.

Run with Python 3 and SymPy from any directory. No ideal factorization is used.
"""

from collections import Counter
from math import gcd

from sympy import Matrix, ZZ, diag, eye
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def evaluation_row(root, q, m):
    denominator = pow(1 + root, -1, q)
    return [
        (pow(root, j, q) + pow(root, 1 - j, q)) * denominator % q
        for j in range(1, m + 1)
    ]


def native_check_matrix(n, q, r):
    """Use the matching in real evaluation coordinates, then impose parity."""
    m = n // 2
    assert pow(r, n, q) == q - 1
    evaluation = Matrix([evaluation_row(pow(r, 2*j + 1, q), q, m) for j in range(m)])
    inverse = evaluation.adjugate() * pow(int(evaluation.det()), -1, q)
    gamma = -pow(r, m, q)
    signs = diag(-gamma, *([gamma] * (m - 1)))
    odd = (inverse * signs * evaluation) % q
    assert (evaluation * odd - signs * evaluation) % q == 0 * eye(m)
    coupled = Matrix(m, m, lambda i, j: odd[i, j] +
                     q * ((int(i + j == m - 1) - odd[i, j]) % 2))
    return (-coupled).row_join(eye(m))


def exact_cut_groups(check, modulus):
    """Image indices from full-rank integer column lattices, at the joint modulus."""
    m, n = check.shape
    full = (1 << n) - 1
    ambient_order = modulus**m
    relations = modulus * eye(m)
    image_orders = []
    duals = []
    for mask in range(full + 1):
        sites = [i for i in range(n) if mask >> i & 1]
        columns = relations.row_join(check[:, sites])
        basis = hermite_normal_form(columns)
        index = abs(int(basis.det()))
        assert ambient_order % index == 0
        image_orders.append(ambient_order // index)
        duals.append(modulus * basis.inv().T)
    assert image_orders[full] == ambient_order
    orders = []
    factors = []
    for mask in range(full + 1):
        opposite = full ^ mask
        dual_sum = duals[mask].row_join(duals[opposite])
        smith = smith_normal_form(dual_sum, domain=ZZ)
        invariants = [abs(int(smith[i, i])) for i in range(m)]
        order = image_orders[mask] * image_orders[opposite] // ambient_order
        assert abs(int(smith[:, :m].det())) == order
        orders.append(order)
        factors.append(invariants)
    return orders, factors


def predicted_order(mask, n, q, r):
    m = n // 2
    sites = set(range(m))
    u = {i for i in sites if mask >> i & 1}
    v = {i for i in sites if mask >> (i + m) & 1}
    both = u & v
    neither = sites - (u | v)
    k = len(u ^ v)
    if both and neither:
        odd_order = q**(k + 2)
    elif both or neither:
        odd_order = q**k
    else:
        d = evaluation_row(r, q, m)
        lam = (1 + r)**2 * pow(n*r, -1, q) % q
        divisor = gcd(q, 1 - 2*lam*sum(d[i]**2 for i in u))
        odd_order = q**m // divisor**2
    split_pairs = len(u ^ {m - 1 - j for j in v})
    return 2**split_pairs * odd_order


def minimum_tree_width(orders):
    """Try every unordered binary partition at every internal node."""
    costs = [0] * len(orders)
    transitions = 0
    for mask in range(1, len(orders)):
        if mask.bit_count() == 1:
            costs[mask] = orders[mask]
            continue
        best = None
        left = (mask - 1) & mask
        while left:
            right = mask ^ left
            if left < right:
                candidate = max(costs[left], costs[right])
                best = candidate if best is None else min(best, candidate)
                transitions += 1
            left = (left - 1) & mask
        costs[mask] = max(orders[mask], best)
    return costs[-1], transitions


def check_fixture(q, r):
    n = 8
    m = n // 2
    orders, factors = exact_cut_groups(native_check_matrix(n, q, r), 2*q)
    for mask, actual in enumerate(orders):
        assert actual == predicted_order(mask, n, q, r), (mask, actual)

    def parity_pair(i):
        return 1 << i | 1 << (2*m - 1 - i)

    pairs = [parity_pair(i) for i in range(m)]
    quartets = [pairs[i] | pairs[m - 1 - i] for i in range(m // 2)]
    tree_masks = [1 << i for i in range(n)] + pairs + quartets
    width, tried = minimum_tree_width(orders)
    assert max(orders[mask] for mask in tree_masks) == width == q*q
    interior = [mask for mask in range(1, len(orders)-1) if 2 <= mask.bit_count() <= n-2]
    assert all(orders[mask] % (q*q) == 0 for mask in interior)
    assert all(sum(value % q == 0 for value in factors[mask]) >= 2 for mask in interior)
    histogram = Counter(orders[1:-1])
    print(f"n={n}, q={q}, r={r}: {sum(histogram.values())} oriented nontrivial cuts")
    print(f"  singleton-side cuts at 2q: {histogram[2*q]}; interior cuts: {len(interior)}")
    print(f"  interior cuts at q^2: {histogram[q*q]}; distinct full orders: {len(histogram)}")
    print(f"  min tree width: {width}; tested unordered subset splits: {tried}")


if __name__ == "__main__":
    for modulus, root in [(17, 3), (289, 224)]:
        check_fixture(modulus, root)
