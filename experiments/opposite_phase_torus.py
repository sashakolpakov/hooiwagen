"""Price opposite projective torus windows using input LLL phases and trace scales.

Both degree-16 fixtures use a size-p logarithm table. The two independent
binomial exponent menus and all root multiples of the plus anchor's phase are
tried before the reference enumeration. HNF intersects the opposite windows.
The center scale follows from the reduction of Tr(K/Q(zeta8))(f*conj(f))/m.
"""

from collections import Counter, defaultdict
from functools import lru_cache

from folded_anchor_windows import native_basis, reduce_rows
from skew_product_path_basis import direct_ball, features, menu, representatives
from skew_product_windows import (
    automorphism,
    ball,
    energy,
    evaluate,
    leading_digit,
    multiply,
    root_cycles,
)
from torus_window_intersection import (
    Intersection,
    lattice,
    lift,
    logarithms,
    product_rank,
    profile,
)


def search(n, p, omega, B, delta=0.99):
    base, logs = logarithms(p)
    N = p - 1
    m = n // 4
    exps = [0] * N
    for r in range(1, p):
        exps[logs[r]] = r
    plus = root_cycles(n, p, omega, 5)[0][1::2]
    minus = [pow(r, -1, p) for r in plus]
    nu = pow(plus[0], m, p)
    rt2 = (nu + pow(nu, -1, p)) % p
    assert rt2 * rt2 % p == 2 and p > 16 * B * B
    blocks = {evaluate(x, nu, p): x for x, _ in ball(4, B)}
    sources = []
    rows = reduce_rows(native_basis(n, p, omega), delta)
    for i, a in enumerate(rows):
        if energy(a) <= B:
            continue
        up = [evaluate(a, r, p) for r in plus]
        dn = [evaluate(a, r, p) for r in minus]
        if min(up) and min(dn):
            phases = []
            for h in range(2 * n):
                w = tuple(
                    pow(r, h, p) * u * pow(v, -1, p) % p
                    for r, u, v in zip(plus, up, dn)
                )
                phases.append((h, w, profile(w, logs, N)))
            sources.append((i, profile(up, logs, N), profile(dn, logs, N), phases))

    def subgroup(menu, roots):
        generators = [
            profile([(1 + s * pow(r, j, p)) % p for r in roots], logs, N)
            for j, s in menu
        ]
        return lattice(generators, N), product_rank(generators)

    # Both sides use fixed families; signs and exponents in a torus are unrestricted.
    left_menus = [((j, 1),) for j in range(1, n // 2, 2)]
    right_menus = [((1, 1), (k, 1)) for k in range(2, n // 2, 2)]
    targets = [
        (e, c, m * (e + c * rt2) % p) for e in range(1, B + 1) for c in range(-e, e + 1)
    ]
    assert all(t for _, _, t in targets)
    seen = set()

    @lru_cache(None)
    def coefficients(signature):
        seen.add(signature)
        values = (1, *(exps[j] for j in signature))
        coeff = tuple(
            sum(v * pow(r, -j, p) for r, v in zip(plus, values)) * pow(m, -1, p) % p
            for j in range(m)
        )
        return values, coeff

    stats = Counter()

    @lru_cache(None)
    def price(signature, w):
        v, coeff = coefficients(signature)
        D = sum(a * a * pow(wi, -1, p) for a, wi in zip(v, w)) % p
        stats["normalized_windows"] += 1
        if D == 0:
            stats["zero_denominator"] += 1
            return ()
        out = []
        for e, c, t in targets:
            exponent = (logs[t] - logs[D]) % N
            if exponent % 2:
                continue
            plus_scale = exps[exponent // 2]
            for scale in (plus_scale, p - plus_scale):
                stats["square_root_scales"] += 1
                selected = []
                for a in coeff:
                    x = blocks.get(a * scale % p)
                    if x is None:
                        break
                    selected.append(x)
                else:
                    f = tuple(x for pos in zip(*selected) for x in pos)
                    if energy(f) != e or evaluate(f, omega, p):
                        continue
                    if all(
                        evaluate(f, r, p) == scale * a * pow(wi, -1, p) % p
                        for r, a, wi in zip(minus, v, w)
                    ):
                        assert multiply(f, automorphism(f, 2 * n - 1))[m] == c
                        out.append((f, scale, D, c))
        return tuple(out)

    hits = []
    for lm in left_menus:
        left, lr = subgroup(lm, plus)
        for rm in right_menus:
            right, rr = subgroup(rm, minus)
            op = Intersection(left, right, N)
            if lr < m or rr < m or op.size > 8:
                continue
            stats["subgroup_pairs"] += 1
            for i, a, _, phases in sources:
                for j, _, b, _ in sources:
                    if i == j:
                        continue
                    for h, w, wh in phases:
                        dest = tuple((x + y) % N for x, y in zip(b, wh))
                        stats["affine_tests"] += 1
                        start = op.witness(a, dest)
                        if start is None:
                            continue
                        stats["nonempty"] += 1
                        for sig in op.signatures(start):
                            for f, scale, D, c in price(sig, w):
                                # Check the claimed CM phase in the full number field.
                                lhs = multiply(f, automorphism(rows[i], 2 * n - 1))
                                rhs = multiply(rows[i], automorphism(f, 2 * n - 1))
                                twist = tuple(
                                    (1 if h < n else -1) * int(k == h % n)
                                    for k in range(n)
                                )
                                if lhs == multiply(twist, rhs):
                                    hits.append(
                                        (f, i, j, h, lm, rm, op.size, scale, D, c)
                                    )
    stats["distinct_projective_signatures"] = len(seen)
    # Separate ablation after all paired prices. An unpaired decoder can cache
    # by signature alone, while the normalized search also depends on the phase.
    raw = set()
    for sig in seen:
        raw.update(lift(sig, plus, base, p, omega, B, blocks))
    stats["unpaired_cached_pivot_trials"] = len(seen) * (len(blocks) - 1)
    stats["unpaired_native_words"] = len(raw)
    assert {record[0] for record in hits} <= raw
    return hits, stats


def replay():
    for p, omega in [(47809, 21588), (99713, 43978)]:
        n = 16
        rows = reduce_rows(native_basis(n, p, omega), 0.99)
        B = min(map(energy, rows)) - 1
        hits, stats = search(n, p, omega, B)
        found = {x[0] for x in hits}
        ref = direct_ball(n, p, omega, B)
        assert found <= ref and ref
        if p == 47809:
            assert (
                found == ref and len(found) == 32 and {energy(f) for f in found} == {8}
            )
            assert {x[3] for x in hits} == {3, 11, 19, 27}
        else:
            assert not found and min(map(energy, ref)) == 8
        print("input", (n, p, omega), "cap", B, "ledger", dict(stats), flush=True)
        print(
            "verified",
            Counter(map(energy, found)),
            "independent reference",
            Counter(map(energy, ref)),
            flush=True,
        )
        if hits:
            print(
                "a first best certificate",
                min(hits, key=lambda x: energy(x[0])),
                flush=True,
            )


def paired_path_replay():
    """Use the trace and component norms on actual paths, with no CM phase menu."""
    n, p, omega, delta = 16, 99713, 43978, 0.99
    rows = reduce_rows(native_basis(n, p, omega), delta)
    B = min(map(energy, rows)) - 1
    m = n // 4
    cycles = root_cycles(n, p, omega, 5)
    r1, r2 = (cyc[1::2] for cyc in cycles)
    nu = pow(r1[0], m, p)
    nv = pow(nu, -1, p)
    assert all(x * y % p == 1 for x, y in zip(r1, r2))
    assert p > 16 * B * B and p**2 > max(map(energy, rows)) ** (n // 2)
    rt2 = (nu + nv) % p
    targets = [
        (e, c, m * (e + c * rt2) % p) for e in range(1, B + 1) for c in range(-e, e + 1)
    ]
    digits = {}
    norms = defaultdict(list)
    for f, cost in ball(4, B):
        a, b = evaluate(f, nu, p), evaluate(f, nv, p)
        digits[a] = f
        norms[a * b % p].append((a, cost))
    _, actions = menu(n, p, cycles)
    stats = Counter()
    keys = set()
    for a in rows:
        if energy(a) <= B:
            continue
        z = multiply(a, automorphism(a, 5))
        start = features(
            [[leading_digit(z, r, p)[1] for r in cyc] for cyc in cycles], p
        )
        for h, _ in representatives(start, actions, p, 2, stats):
            if h[-2:] != (1, 1):
                continue
            profiles = []
            for i in (0, 1):
                v = []
                acc = 1
                for j in range(1, n // 2, 2):
                    v.append(acc)
                    acc = acc * h[1 + i * (n // 2) + j] % p
                assert acc == 1
                profiles.append(tuple(v))
            keys.add(tuple(profiles))

    def inverse(v, r):
        return [
            sum(a * pow(site, -j, p) for a, site in zip(v, r)) * pow(m, -1, p) % p
            for j in range(m)
        ]

    found = set()
    for v, w in keys:
        V, W = inverse(v, r1), inverse(w, r2)
        D = sum(a * b for a, b in zip(v, w)) % p
        if not D or any(bool(a) != bool(b) for a, b in zip(V, W)):
            stats["trace_or_support_rejections"] += 1
            continue
        for e, c, T in targets:
            k = T * pow(D, -1, p) % p
            bins = [norms.get(k * a * b % p, []) for a, b in zip(V, W)]
            stats["trace_targets"] += 1
            if not all(bins):
                continue
            # q_F(F_j) is the scalar coefficient of F_j Fbar_j. Its uniqueness
            # within each norm bin here is checked by the exact dictionary.
            energies = [{cost for _, cost in part} for part in bins]
            assert all(len(l) == 1 for l in energies)
            if sum(next(iter(l)) for l in energies) != e:
                continue
            stats["passed_block_norms"] += 1
            i = min((j for j, x in enumerate(V) if x), key=lambda j: len(bins[j]))
            for a, _ in bins[i]:
                s = a * pow(V[i], -1, p) % p
                t = k * pow(s, -1, p) % p
                stats["candidate_scale_pairs"] += 1
                bs = [digits.get(s * x % p) for x in V]
                if any(b is None for b in bs):
                    continue
                if any(evaluate(b, nv, p) != t * x % p for b, x in zip(bs, W)):
                    continue
                f = tuple(x for pos in zip(*bs) for x in pos)
                if energy(f) == e and not evaluate(f, omega, p):
                    assert multiply(f, automorphism(f, 2 * n - 1))[m] == c
                    found.add(f)
    direct = direct_ball(n, p, omega, B)
    assert (
        found <= direct
        and found
        and min(map(energy, found)) == min(map(energy, direct)) == 8
    )
    print(
        "phase-free paired path input",
        (n, p, omega),
        "cap",
        B,
        "distinct profile pairs",
        len(keys),
    )
    print(
        "phase-free ledger",
        dict(stats),
        "verified",
        Counter(map(energy, found)),
        "uncoupled signed pivot trials per distinct plus profile",
        len({v for v, _ in keys}) * (len(digits) - 1),
    )


if __name__ == "__main__":
    replay()
    paired_path_replay()
