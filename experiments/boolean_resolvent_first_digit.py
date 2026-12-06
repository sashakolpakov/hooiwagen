"""Acquire first reciprocal-trace symbol menus on an input-conditioned graph."""

from itertools import combinations, product

from flint import fmpz_mod_poly_ctx

N, P, ROOT = 32, 193, 125
POWERS = range(1, N, 2)


def lifted_root():
    correction = -((pow(ROOT, N, P * P) + 1) // P)
    return ROOT + P * (correction * pow(N * pow(ROOT, N - 1, P), -1, P) % P)


def transitions(state, site, lift):
    used, residue = state
    weight = pow(lift, site, P * P)
    for digit in (-1, 0, 1):
        target_used = used + digit * digit
        if target_used > 3:
            continue
        raw = residue + weight * digit
        target = target_used, raw % P
        # The second physical evaluation is minus the first on all odd sites.
        # Use potentials residue and -residue at the two base-prime sites.
        step = (raw - target[1]) // P
        yield target, (step % P, -step % P)


def viable_states(lift):
    reachable = [{(0, 0)}]
    for site in POWERS:
        reachable.append(
            {
                target
                for state in reachable[-1]
                for target, _ in transitions(state, site, lift)
            }
        )
    good = [set() for _ in reachable]
    good[-1] = {(3, 0)}
    for level in reversed(range(len(POWERS))):
        for state in reachable[level]:
            if any(
                target in good[level + 1]
                for target, _ in transitions(state, POWERS[level], lift)
            ):
                good[level].add(state)
    return good


def add_to_basis(pivots, rows, pair, degree):
    x, y = pair
    row = [
        pow(x, i, P) * pow(y, total - i, P) % P
        for total in range(degree + 1)
        for i in range(total + 1)
    ]
    for col, value in enumerate(row):
        if not value:
            continue
        if col not in pivots:
            inv = pow(value, -1, P)
            pivots[col] = [a * inv % P for a in row]
            rows.add(pair)
            return
        old = pivots[col]
        for j in range(col, len(row)):
            row[j] = (row[j] - value * old[j]) % P


def terminal_basis(lift, good, cap):
    data = {(0, 0): {(0, 0)}}
    degree = 2 * (cap + 1)
    for level, site in enumerate(POWERS):
        next_data, bases = {}, {}
        for state, pairs in data.items():
            for target, (dx, dy) in transitions(state, site, lift):
                if target not in good[level + 1]:
                    continue
                seeds, pivots = (
                    next_data.setdefault(target, set()),
                    bases.setdefault(target, {}),
                )
                for x, y in sorted(pairs):
                    key = (x + dx) % P, (y + dy) % P
                    if key not in seeds:
                        add_to_basis(pivots, seeds, key, degree)
        data = next_data
    return data[(3, 0)]


def get_values(pairs, t, c):
    result = set()
    for x, y in pairs:
        a, b = (x + t * ROOT + c) % P, (y - t * ROOT + c) % P
        if a and b:
            result.add((pow(a, -1, P) + pow(b, -1, P)) % P)
    return result


def original_check(lift):
    all_pairs = set()
    words = zeros = 0
    for inds in combinations(POWERS, 3):
        for signs in product((1, -1), repeat=3):
            raw = sum(sign * pow(lift, i, P * P) for i, sign in zip(inds, signs)) % (
                P * P
            )
            if raw % P:
                continue
            words += 1
            x = raw // P
            all_pairs.add((x, -x % P))
            if not x:
                zeros += 1
    return words, zeros, all_pairs


def main():
    lift = lifted_root()
    good = viable_states(lift)
    measured = {}
    for cap in (1, 2):
        pairs = terminal_basis(lift, good, cap)
        for c in (0, 1, 2):
            readings = get_values(pairs, 1, c)
            measured[cap, c] = readings if len(readings) <= cap else None
        print(
            f"K={cap}, {len(pairs)} terminal representative pairs, "
            f"menus at c=0,1,2: {[measured[cap, c] for c in (0, 1, 2)]}"
        )
    # This chart also admits a complete input-only first digit at t=0, with
    # K=16. The graph enforces y=-x, so Q(C)=C^2-x^2 for each output.
    full_cap = 16
    # On this chart a univariate degree-2(K+1) evaluation basis is equivalent
    # to the bivariate restriction. A cap of degree+1 distinct x realizes it
    # by Vandermonde, including at internal states.
    degree = 2 * (full_cap + 1)
    live = {(0, 0): {0}}
    for level, site in enumerate(POWERS):
        new = {}
        for state, xs in live.items():
            for target, (dx, _) in transitions(state, site, lift):
                if target in good[level + 1]:
                    pool = new.setdefault(target, set())
                    for x in xs:
                        if len(pool) < degree + 1:
                            pool.add((x + dx) % P)
        live = new
    reps = {(x, -x % P) for x in live[(3, 0)]}
    field = fmpz_mod_poly_ctx(P)
    acquired = set()
    sizes = []
    for c in (1, 2, 3):
        menu = get_values(reps, 0, c)
        assert len(menu) <= full_cap
        sizes.append(len(menu))
        for value in menu:
            assert value
            x_sq = (c * c - 2 * c * pow(value, -1, P)) % P
            acquired.update(int(x) for x, _ in field([-x_sq, 0, 1]).roots())
    print(
        f"K={full_cap}, unshifted menu sizes {sizes}, {len(acquired)} acquired native first digits"
    )
    # Independent check uses the original conditioned words only AFTER the menus.
    words, zeros, all_pairs = original_check(lift)
    for (cap, c), readings in measured.items():
        actual = get_values(all_pairs, 1, c)
        assert (len(actual) > cap and readings is None) or readings == actual
    assert acquired == {x for x, _ in all_pairs}
    assert measured[1, 0] == {0} and measured[1, 1] is None
    print(
        f"{sum(map(len, good))} live graph states; {words} accepted odd-support words, "
        f"{len(all_pairs)} distinct individual digits; {zeros} unshifted zero digits."
    )


if __name__ == "__main__":
    main()
