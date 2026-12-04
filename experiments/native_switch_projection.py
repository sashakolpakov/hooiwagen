"""Learn every small binary residual histogram of an unknown modular row."""

from collections import Counter
from itertools import combinations, product

from folded_anchor_windows import energy, evaluate


def rref(rows, columns, p):
    """Canonical equations on the first columns; the final entry is the target."""
    m = [[x % p for x in row] for row in rows]
    head = 0
    for j in range(columns):
        i = next((i for i in range(head, len(m)) if m[i][j]), None)
        if i is None:
            continue
        m[head], m[i] = m[i], m[head]
        inverse = pow(m[head][j], -1, p)
        m[head] = [x * inverse % p for x in m[head]]
        for i, row in enumerate(m):
            if i != head and row[j]:
                m[i] = [(x - row[j] * y) % p for x, y in zip(row, m[head])]
        head += 1
    if any(row[-1] for row in m[head:]):
        return None
    return tuple(tuple(row) for row in m[:head])


def chart(cell, d, p):
    pivots = [next(i for i, x in enumerate(row[:d]) if x) for row in cell]
    free = [i for i in range(d) if i not in pivots]
    base = [0] * d
    directions = []
    for j, row in zip(pivots, cell):
        base[j] = row[-1]
    for j in free:
        v = [0] * d
        v[j] = 1
        for k, row in zip(pivots, cell):
            v[k] = -row[j] % p
        directions.append(tuple(v))
    return free, tuple(base), directions


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def sub(a, b, p):
    return tuple((x - y) % p for x, y in zip(a, b))


def restricted(c, A, base, directions, p):
    return ((c - dot(A, base)) % p, *(-dot(A, v) % p for v in directions))


def histogram(rows, width, p, cap=None):
    states = {(0,) * width}
    for row in rows:
        states |= {add(x, row, p) for x in states}
        if cap is not None and len(states) > cap:
            break
    return states


def learn(c, A, d, p, cap):
    stats = Counter()
    seen = set()
    leaves = {}

    def visit(cell):
        if cell in seen:
            stats["repeated_cells"] += 1
            return
        seen.add(cell)
        stats["cells"] += 1
        free, base, dirs = chart(cell, d, p)
        states = {(0,) * (len(free) + 1)}
        for value, column in zip(c, A):
            form = restricted(value, column, base, dirs, p)
            stats["function_additions"] += len(states)
            states |= {add(x, form, p) for x in states}
            if len(states) <= cap:
                continue
            stats["overflows"] += 1
            # Prefix choices extend to full corners by zeroing later bits.
            choices = sorted(states)[: cap + 1]
            for u, v in combinations(choices, 2):
                stats["equalities_checked"] += 1
                w = sub(u, v, p)
                if not any(w[1:]):
                    stats["inconsistent_equalities"] += 1
                    continue
                row = [0] * (d + 1)
                for i, a in zip(free, w[1:]):
                    row[i] = a
                row[-1] = -w[0] % p
                child = rref([*cell, row], d, p)
                assert child is not None and len(child) == len(cell) + 1
                visit(child)
            return
        leaves[cell] = states
        stats["leaves"] += 1

    visit(())
    return leaves, stats


def rank(rows, d, p):
    return len(rref([(*v, 0) for v in rows], d, p))


def native_readout(c, A, base_native, base_local, p, cap, leaves):
    d = len(base_local)
    # A basis of the union of parameter flats comes from one point and its
    # unit translations in each free coordinate. No field-sized loop here.
    menu = set()
    for cell in leaves:
        _, b, dirs = chart(cell, d, p)
        menu.add(b)
        menu.update(add(b, v, p) for v in dirs)
    chosen = []
    for row in sorted(menu):
        if rank([*chosen, row], d, p) > len(chosen):
            chosen.append(row)
    if len(chosen) < d:
        return None
    errors = [tuple((x - dot(row, a)) % p for row in chosen) for x, a in zip(c, A)]
    residuals = histogram(errors, d, p)
    assert len(residuals) <= cap**d
    labels = set()
    words = set()
    corner_trials = 0
    for r in residuals:
        target = [(dot(v, base_local) - base_native - z) % p for v, z in zip(chosen, r)]
        sol = rref([(*v, t) for v, t in zip(chosen, target)], d, p)
        y = tuple(row[-1] for row in sol)
        # A genuine corner gives ONE affine function on each whole terminal
        # cell. Require membership in each completed cell's actual forms.
        if not all(
            restricted(-base_native, sub(y, base_local, p), *chart(C, d, p)[1:], p)
            in forms
            for C, forms in leaves.items()
        ):
            continue
        labels.add(y)
        equations = [(*c, -base_native)]
        equations.extend((*row, z) for row, z in zip(zip(*errors), r))
        sol = rref(equations, len(c), p)
        if sol is None:
            continue
        _, v, dirs = chart(sol, len(c), p)
        for free_bits in product((0, 1), repeat=len(dirs)):
            corner_trials += 1
            e = tuple(
                (a + sum(b * t[i] for b, t in zip(free_bits, dirs))) % p
                for i, a in enumerate(v)
            )
            if any(t not in (0, 1) for t in e):
                continue
            assert (base_native + dot(c, e)) % p == 0
            assert add(base_local, tuple(dot(axis, e) for axis in zip(*A)), p) == y
            words.add(e)
    return chosen, residuals, labels, words, corner_trials


def instance(n, p, omega, d, t, sites):
    # All-positive unit base, and physical switches from +1 to -1.
    a = tuple(sum(pow(t, j // d, p) for j in sites if j % d == i) % p for i in range(d))
    A = [
        tuple(-2 * pow(t, j // d, p) % p if j % d == i else 0 for i in range(d))
        for j in sites
    ]
    b = sum(pow(omega, j, p) for j in sites) % p
    c = [-2 * pow(omega, j, p) % p for j in sites]
    return b, a, c, A


def audit_instance(n, p, omega, d, t, sites, cap, exhaustive=True, shear=False):
    b, a, c, A = instance(n, p, omega, d, t, sites)
    if shear:
        assert d == 4

        def mix(z):
            return (z[0], z[1], (z[0] + z[2]) % p, (z[1] + z[3]) % p)

        a = mix(a)
        A = [mix(v) for v in A]
    leaves, stats = learn(c, A, d, p, cap)
    for cell in leaves:
        stats[f"leaf_dimension_{d - len(cell)}"] += 1
    if exhaustive:
        brute = set()
        for lam in product(range(p), repeat=d):
            R = [((v - dot(lam, w)) % p,) for v, w in zip(c, A)]
            if len(histogram(R, 1, p, cap)) <= cap:
                brute.add(lam)
        covered = set()
        for cell in leaves:
            _, base, dirs = chart(cell, d, p)
            for v in product(range(p), repeat=len(dirs)):
                covered.add(
                    tuple(
                        (x + sum(a * b[i] for a, b in zip(v, dirs))) % p
                        for i, x in enumerate(base)
                    )
                )
        assert covered == brute
        stats["audit_rows"] = p**d
    switched = native_readout(c, A, b, a, p, cap, leaves)
    raw = set()
    true = set()
    for bits in product((0, 1), repeat=len(sites)):
        y = add(a, tuple(dot(axis, bits) for axis in zip(*A)), p)
        raw.add(y)
        if (b + dot(c, bits)) % p == 0:
            true.add(bits)
    transfer = rref([(*u, v) for u, v in zip(A, c)], d, p) is not None
    if switched is not None:
        _rows, R, Y, words, count = switched
        assert words == true
        stats.update(
            full_rank_calls=1,
            joint_residual_tuples=len(R),
            candidate_labels=len(Y),
            binary_free_assignments=count,
        )
    return stats, transfer, raw, true, switched


def run():
    n, p, w, d = 8, 17, 3, 2
    # Predeclare one off-native primitive lower site and all triples of unit sites.
    t = min(x for x in range(1, p) if pow(x, n // d, p) == p - 1 and x != pow(w, d, p))
    cap = 2
    totals = Counter()
    recovered = set()
    true_words = set()
    strict = []
    for sites in combinations(range(n), 3):
        stat, trans, raw, bits, out = audit_instance(n, p, w, d, t, sites, cap)
        totals.update(stat)

        def physical(z, sites):
            v = [0] * n
            for j, b in zip(sites, z):
                v[j] = 1 - 2 * b
            return tuple(v)

        true_words.update(physical(z, sites) for z in bits)
        if out is None:
            continue
        rows, _R, Y, new, work = out
        recovered.update(physical(z, sites) for z in new)
        if not trans and len(Y) < len(raw) and new:
            strict.append((sites, rows, len(raw), len(Y), len(new), work, dict(stat)))
    # Independent coefficient-shell check at the native root, including pure
    # digits at every admissible energy. Through three only 0,+1,-1 occur.
    exact = {
        x
        for x in product((-1, 0, 1), repeat=n)
        if 0 < energy(x) <= 3 and not evaluate(x, w, p)
    }
    assert exact == true_words and all(energy(x) == 3 for x in exact)
    assert recovered <= exact and strict

    def rot(x):
        return (-x[-1], *x[:-1])

    def orbit(x):
        o = set()
        for _ in range(2 * n):
            o.add(x)
            x = rot(x)
        return o

    recovered_orbits = {min(orbit(x)) for x in recovered}
    true_orbits = {min(orbit(x)) for x in exact}
    assert len(exact) == len(recovered) == 32 and recovered_orbits == true_orbits
    assert len(strict) == 16
    print(
        {
            "input": (n, p, w),
            "lower_site": t,
            "cap": cap,
            "charts": 56,
            "original_words": len(exact),
            "read_words": len(recovered),
            "original_orbits": len(true_orbits),
            "read_orbits": len(recovered_orbits),
            "useful_occupied_charts": len(strict),
            "example": strict[0],
            "totals": dict(totals),
        }
    )

    # Same occupied physical chart in four slots, with an invertible coordinate
    # shear. The qualifying parameters now form two oblique planes, each with
    # 17^2 points. Their implicit description alone drives the readout.
    stats, trans, raw, truth, assembled = audit_instance(
        8, 17, 3, 4, 4, (0, 1, 4), 2, shear=True
    )
    assert not trans and len(raw) == 8 and stats["leaf_dimension_2"] == 2
    assert assembled is not None
    _, tuples, labels, words, trials = assembled
    assert (
        len(tuples) == len(labels) == trials == 4 and words == truth and len(truth) == 2
    )
    print(
        {
            "control": "two oblique planes",
            "field_rows_audited": stats["audit_rows"],
            "occupied_parameter_points": 2 * 17**2,
            "implicit_leaves": stats["leaves"],
            "candidate_labels": len(labels),
            "native_corners": len(words),
        }
    )


if __name__ == "__main__":
    run()
