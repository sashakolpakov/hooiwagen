"""Price saturated half-degree carrier lines on native split primes.

Requires python-flint. A bounded menu gives a native upper bound. The replay
checks the degree-eight result with an independent scaled-residue table.
"""
import argparse
from itertools import combinations, product
import json
from math import gcd

from flint import fmpz, fmpz_mat

from exact_svp import NodeLimit, enumerate_minimum


def check_input(n, p, omega):
    if n < 2 or n & (n - 1) or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("expected a dyadic degree, a split odd prime and a root of order 2n")
    if p == 2:
        raise ValueError("expected an odd prime")


def norm(word):
    return sum(x * x for x in word)


def syndrome(word, omega, p):
    return sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p


def carrier_matrix(n, p, omega, scale, denominator=1, correction=()):
    """Rows test <den*h+p*z, J^(2t) x> with negative wrapping."""
    if scale % p == 0 or denominator <= 0 or denominator % p == 0:
        raise ValueError("the scale and clearing denominator must be units modulo p")
    h = [denominator * ((scale * pow(omega, i, p) + p // 2) % p - p // 2)
         for i in range(n)]
    for i, z in correction:
        if not 0 <= i < n:
            raise ValueError("correction coordinate out of range")
        h[i] += p * z
    extended = h + [-v for v in h]
    return fmpz_mat([extended[2 * t:2 * t + n] for t in range(n // 2)])


def saturated_kernel(matrix):
    """The zero rows of U*A^T give the full integral kernel in physical coordinates."""
    at = matrix.transpose()
    hnf, transform = at.hnf(transform=True)
    assert transform * at == hnf and abs(transform.det()) == 1
    rank = matrix.nrows()
    assert hnf.rank() == rank
    assert all(not any(row) for row in hnf.tolist()[rank:])
    return fmpz_mat(transform.tolist()[rank:])


def price_basis(basis, node_limit):
    """Price the entire row lattice. The first basis bound requires no supplied target."""
    reduced, change = basis.lll(transform=True)
    assert change * basis == reduced and abs(change.det()) == 1
    rows = [tuple(map(int, row)) for row in reduced.tolist()]
    upper = min(map(norm, rows))
    gram = [[int(z) for z in row] for row in (reduced * reduced.transpose()).tolist()]
    try:
        price, minimizers, nodes = enumerate_minimum(gram, upper, node_limit)
    except NodeLimit:
        return {"status": "unknown", "node_cap": node_limit, "basis_upper": upper}
    coeffs = minimizers[0]
    physical = tuple(sum(c * x for c, x in zip(coeffs, column)) for column in zip(*rows))
    assert norm(physical) == price and any(physical)
    return {"status": "exact", "price": price, "witness": physical, "nodes": nodes,
            "basis_upper": upper, "rank": len(rows), "minimizers": len(minimizers)}


def price_line(n, p, omega, scale, denominator, correction, node_limit):
    matrix = carrier_matrix(n, p, omega, scale, denominator, correction)
    result = price_basis(saturated_kernel(matrix), node_limit)
    if result["status"] == "exact":
        word = result["witness"]
        assert not any((matrix * fmpz_mat([[x] for x in word])).entries())
        assert syndrome(word, omega, p) == 0
    return result


def price_pure(n, p, omega, node_limit):
    m = n // 2
    # The free digits y[1:] and a multiple of p in y[0] parametrize the kernel.
    basis = [[p] + [0] * (m - 1)]
    for i in range(1, m):
        row = [-pow(omega, 2 * i, p)] + [0] * (m - 1)
        row[i] = 1
        basis.append(row)
    result = price_basis(fmpz_mat(basis), node_limit)
    if result["status"] == "exact":
        word = tuple(y for x in result["witness"] for y in (x, 0))
        assert syndrome(word, omega, p) == 0 and norm(word) == result["price"]
        result["witness"] = word
    return result


def corrections(n, p, max_sites, max_entry, max_den):
    yield 1, ()
    values = tuple(v for v in range(-max_entry, max_entry + 1) if v)
    for count in range(1, min(n, max_sites) + 1):
        for sites in combinations(range(n), count):
            for entries in product(values, repeat=count):
                for den in range(1, max_den + 1):
                    if den % p and gcd(den, *entries) == 1:
                        yield den, tuple(zip(sites, entries))


def search(n, p, omega, scale_limit, max_sites=0, max_entry=1, max_den=1,
           node_limit=100000, chart_limit=100000):
    check_input(n, p, omega)
    if min(scale_limit, node_limit, chart_limit, max_den) < 1 or min(max_sites, max_entry) < 0:
        raise ValueError("invalid search limits")
    pure = price_pure(n, p, omega, node_limit)
    best = None if pure["status"] == "unknown" else dict(pure, kind="pure")
    count, unknown, nodes = 0, int(pure["status"] == "unknown"), pure.get("nodes", 0)

    def report(complete):
        return {"degree": n, "prime": p, "root": omega, "pure": pure,
                "lines_priced": count, "unknown_subcalls": unknown,
                "completed_sphere_nodes": nodes, "node_cap_per_subcall": node_limit,
                "menu_completed": complete, "native_upper": best}

    for den, z in corrections(n, p, max_sites, max_entry, max_den):
        for g in range(1, min(p - 1, scale_limit) + 1):
            if count == chart_limit:
                return report(False)
            result = price_line(n, p, omega, g, den, z, node_limit)
            count += 1
            if result["status"] == "unknown":
                unknown += 1
                continue
            nodes += result["nodes"]
            if best is None or result["price"] < best["price"]:
                best = dict(result, kind="carrier", scale=g, denominator=den, correction=z)
    return report(True)


def replay(node_limit):
    # Menu and energy initialization precede any ground-truth computation.
    n, p, omega = 8, 337, 191
    small = search(n, p, omega, 4 * n, node_limit=node_limit)
    if small["unknown_subcalls"]:
        return {"degree_eight": small, "status": "unknown"}
    from native_target_selection import select_table
    reference = select_table(n, p, omega)
    assert small["menu_completed"] and small["native_upper"]["price"] == reference.optimum == 6
    small["independent_native_minimum"] = reference.optimum
    small["reference_table_transitions"] = reference.build_count

    # This is a supplied line. Its pricing receives neither the native minimum
    # nor the previously published word. The latter is checked independently.
    n, p, omega = 64, 67073, 1266
    check_input(n, p, omega)
    z = ((13, 1), (17, -1), (55, -1))
    large = price_line(n, p, omega, 122, 1, z, node_limit)
    from native_cofactor import REPRESENTATIVE
    word = fmpz_mat([[v] for v in REPRESENTATIVE])
    raw = carrier_matrix(n, p, omega, 122) * word
    carries = [(r, int(v) // p) for r, v in enumerate(raw.entries()) if v]
    assert all(v % p == 0 for v in raw.entries()) and carries == [(7, -1), (18, -1), (20, 1)]
    assert not any((carrier_matrix(n, p, omega, 122, 1, z) * word).entries())
    assert norm(REPRESENTATIVE) == 4 and syndrome(REPRESENTATIVE, omega, p) == 0
    if large["status"] == "exact":
        assert large["price"] == 4
    return {"degree_eight": small, "degree_sixty_four_supplied_line": large,
            "degree_sixty_four_chart": {"scale": 122, "correction": z, "raw_carries": carries}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", nargs="*", type=int, metavar="N_P_ROOT")
    parser.add_argument("--scale-limit", type=int, help="default 4n")
    parser.add_argument("--sites", type=int, default=0)
    parser.add_argument("--entry", type=int, default=1)
    parser.add_argument("--denominator", type=int, default=1)
    parser.add_argument("--node-limit", type=int, default=100000)
    parser.add_argument("--chart-limit", type=int, default=100000)
    args = parser.parse_args()
    if not args.native:
        result = replay(args.node_limit)
    elif len(args.native) == 3:
        n, p, omega = args.native
        result = search(n, p, omega, 4 * n if args.scale_limit is None else args.scale_limit,
                        args.sites, args.entry, args.denominator, args.node_limit, args.chart_limit)
    else:
        parser.error("supply n p omega, or no arguments for the replays")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
