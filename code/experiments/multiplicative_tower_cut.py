"""Price native words with even block in u*E and odd block in v*E.

In F = Q[Y]/(Y^(n/2)+1), E is the standard embedded dyadic subfield of the
specified degree. The finite menu uses independent signed powers of 1+Y and
allows an arbitrary root of unity on each block. The default fixture is
(8, 193, 3). It includes a separate native residue-table audit. For other
inputs, request the table with --audit. Requires python-flint.
"""
import argparse
import json
from math import gcd

from flint import fmpz_mat

from half_degree_carrier_cut import check_input, norm, price_basis, saturated_kernel, syndrome


def negate_wrap(word, offset):
    """Multiply a coefficient word by Y^offset, for 0 <= offset < len(word)."""
    if not offset:
        return tuple(word)
    return tuple(-v for v in word[-offset:]) + tuple(word[:-offset])


def multiply(left, right):
    result = [0] * len(left)
    for i, value in enumerate(right):
        if value:
            for j, coefficient in enumerate(negate_wrap(left, i)):
                result[j] += value * coefficient
    return tuple(result)


def primitive(word):
    """Choose an integral representative up to nonzero rational scale."""
    divisor = gcd(*word)
    if divisor == 0:
        raise ValueError("a carrier must be nonzero")
    if next(value for value in word if value) < 0:
        divisor = -divisor
    return tuple(value // divisor for value in word)


def signed_powers(m, radius):
    one = (1,) + (0,) * (m - 1)
    positive = (1, 1) + (0,) * (m - 2)
    # (1+Y)(1-Y+...-Y^(m-1)) = 2. Rational scales preserve the E-line.
    negative = tuple((-1) ** i for i in range(m))
    powers = {0: one}
    for e in range(1, radius + 1):
        powers[e] = primitive(multiply(powers[e - 1], positive))
        powers[-e] = primitive(multiply(powers[1 - e], negative))
    return powers


def block_lattice(carrier, subdegree):
    """Canonical basis of the full integral intersection with carrier*E."""
    m = len(carrier)
    if not 1 <= subdegree < m or m % subdegree:
        raise ValueError("the subdegree must be a proper positive divisor of n/2")
    carrier = primitive(carrier)
    step = m // subdegree
    rows = fmpz_mat([negate_wrap(carrier, j * step) for j in range(subdegree)])
    equations = saturated_kernel(rows)
    saturated = saturated_kernel(equations).hnf()
    assert saturated.nrows() == subdegree and (saturated * equations.transpose()).is_zero()
    return saturated


def impose_evaluation(basis, omega, p):
    """Restrict an independent row basis to the original evaluation kernel."""
    values = [int(syndrome(row, omega, p)) for row in basis.tolist()]
    pivot = next((i for i, value in enumerate(values) if value), None)
    if pivot is None:
        return basis
    inverse = pow(values[pivot], -1, p)
    coeffs = []
    for j, value in enumerate(values):
        row = [0] * len(values)
        if j == pivot:
            row[pivot] = p
        else:
            row[j] = 1
            row[pivot] = -(value * inverse % p)
        coeffs.append(row)
    change = fmpz_mat(coeffs)
    assert abs(change.det()) == p
    return change * basis


def price_blocks(even, odd, p, omega, node_limit):
    rows = []
    for block, parity in ((even, 0), (odd, 1)):
        for half in block.tolist():
            row = [0] * (2 * len(half))
            row[parity::2] = half
            rows.append(row)
    basis = impose_evaluation(fmpz_mat(rows), omega, p)
    assert all(syndrome(row, omega, p) == 0 for row in basis.tolist())
    result = price_basis(basis, node_limit)
    if result["status"] == "exact":
        word = result["witness"]
        assert norm(word) == result["price"] and syndrome(word, omega, p) == 0
        for parity, block in ((0, even), (1, odd)):
            assert fmpz_mat(block.tolist() + [list(word[parity::2])]).rank() == block.nrows()
    return result


def price_chart(n, p, omega, subdegree, u, v, node_limit=100000):
    """Price two supplied nonzero F-scalars in integral coefficient coordinates."""
    check_input(n, p, omega)
    if len(u) != n // 2 or len(v) != n // 2 or node_limit < 1:
        raise ValueError("expected n/2 coefficients per carrier and a positive node limit")
    return price_blocks(block_lattice(u, subdegree), block_lattice(v, subdegree), p, omega, node_limit)


def search(n, p, omega, subdegree, max_exponent, node_limit=100000):
    check_input(n, p, omega)
    if n < 4 or max_exponent < 0 or node_limit < 1:
        raise ValueError("expected n >= 4, nonnegative exponent cap and positive node cap")
    if not 1 <= subdegree < n // 2 or (n // 2) % subdegree:
        raise ValueError("the subdegree must be a proper positive divisor of n/2")
    powers = signed_powers(n // 2, max_exponent)
    # Multiplication by Y^(m/d) is already a unit action in E. The remaining
    # shifts represent all roots of unity up to their action on this E-line.
    blocks = {}
    for e, carrier in powers.items():
        for shift in range((n // 2) // subdegree):
            basis = block_lattice(negate_wrap(carrier, shift), subdegree)
            key = tuple(tuple(map(int, row)) for row in basis.tolist())
            blocks.setdefault(key, (e, shift, basis))
    history = []
    best = None
    for radius in range(max_exponent + 1):
        priced = unknown = nodes = 0
        for i, even_shift, even in blocks.values():
            for j, odd_shift, odd in blocks.values():
                if max(abs(i), abs(j)) != radius:
                    continue
                result = price_blocks(even, odd, p, omega, node_limit)
                priced += 1
                if result["status"] != "exact":
                    unknown += 1
                    continue
                nodes += result["nodes"]
                if best is None or result["price"] < best["price"]:
                    best = dict(result, exponents=(i, j), shifts=(even_shift, odd_shift))
        history.append(dict(radius=radius, new_charts=priced, unknown=unknown,
                            completed_nodes=nodes, best_through_radius=best))
    return dict(n=n, p=p, omega=omega, subdegree=subdegree, generator="1+Y",
                exponent_cap=max_exponent, sphere_node_cap=node_limit,
                distinct_charts=len(blocks) ** 2, levels=history)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", nargs="*", type=int, metavar="N_P_OMEGA")
    parser.add_argument("--subdegree", type=int, help="degree of E, default n/4")
    parser.add_argument("--max-exponent", type=int, default=2)
    parser.add_argument("--node-limit", type=int, default=100000)
    parser.add_argument("--audit", action="store_true", help="run a separate native residue table")
    args = parser.parse_args()
    if len(args.native) not in (0, 3):
        parser.error("supply n p omega together")
    n, p, omega = args.native or (8, 193, 3)
    degree = args.subdegree if args.subdegree is not None else n // 4
    try:
        result = search(n, p, omega, degree, args.max_exponent, args.node_limit)
    except ValueError as error:
        parser.error(str(error))
    if args.audit or not args.native:
        from native_target_selection import select_table
        check = select_table(n, p, omega)
        best = result["levels"][-1]["best_through_radius"]
        assert best is None or best["price"] >= check.optimum
        result["independent_audit"] = dict(native_minimum=check.optimum, transitions=check.build_count,
                                            attained=best is not None and best["price"] == check.optimum)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
