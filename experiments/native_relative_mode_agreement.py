"""Price short native repairs of lane majorities, and audit native Fourier-mode agreement."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import factorial, isqrt

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def lanes(word, m):
    b = len(word) // m
    return tuple(tuple(word[i] for i in range(j, len(word), b)) for j in range(b))


def physical(blocks):
    return tuple(v for physical_row in zip(*blocks) for v in physical_row)


def majority(a, b, c):
    if a == b or a == c:
        return a
    if b == c:
        return b
    return (0,) * len(a)


def templates(refs):
    """Repeated members of a triple give a single reference."""
    return {
        tuple(majority(x, y, z) for x, y, z in zip(a, b, c))
        for a, b, c in combinations(refs, 3)
    }


def repair(base, p, omega, cap, changes, block_options, work):
    """Return every nonzero native word within 0, 1 or 2 changed block positions."""
    b = len(base)
    raw = evaluate(physical(base), omega, p)
    cost = energy(physical(base))
    need = -raw % p
    answers = set()

    def check(edits, final_cost):
        if not 0 < final_cost <= cap:
            return
        blocks = list(base)
        for j, z in edits:
            blocks[j] = z
        word = physical(blocks)
        assert energy(word) == final_cost and evaluate(word, omega, p) == 0
        answers.add(word)

    if need == 0:
        check([], cost)
    if not changes:
        return answers
    power = 1
    theta = pow(omega, b, p)
    prior = defaultdict(list)
    for j, current in enumerate(base):
        value = evaluate(current, theta, p)
        weight = energy(current)
        additions = []
        for z, new_value, new_weight in block_options:
            if z == current:
                continue
            key = (new_value - value) * power % p
            dc = new_weight - weight
            work["moves"] += 1
            if key == need:
                check([(j, z)], cost + dc)
            if changes == 2:
                work["pair lookups"] += 1
                for h, y, old_dc in prior.get((need - key) % p, ()):
                    check([(h, y), (j, z)], cost + dc + old_dc)
                additions.append((key, z, dc))
        for key, z, dc in additions:
            prior[key].append((j, z, dc))
        power = power * omega % p
    return answers


def first_shell_audit(n, p, omega):
    """Grade at most three is direct. Grade four uses two signed pairs, or one double digit."""
    pw = [pow(omega, j, p) for j in range(n)]
    checked = 0
    for k in (1, 2, 3):
        for indices in combinations(range(n), k):
            for signs in product((-1, 1), repeat=k):
                checked += 1
                assert sum(pw[j] * s for j, s in zip(indices, signs)) % p
    pairs = defaultdict(list)
    for i, j in combinations(range(n), 2):
        for a, b in product((-1, 1), repeat=2):
            pairs[(a * pw[i] + b * pw[j]) % p].append((i, a, j, b))
    assert all(2 * v % p for v in pw)
    answers = set()
    for key, group in pairs.items():
        for i, a, j, b in group:
            for u, c, v, d in pairs.get(-key % p, ()):
                if j < u:
                    x = [0] * n
                    x[i], x[j], x[u], x[v] = a, b, c, d
                    answers.add(tuple(x))
    return checked, answers


def cutoff(n, p, b, cap, r, m):
    D = 1
    C2 = (r + 1) ** 2 * r**r * m * cap if r > 1 else cap
    # Rank one uses the two-lane squared-coefficient norm directly.
    while D < b and p ** (2 * D) <= C2**n:
        D *= 2
    return min(b, D * (r * factorial(r)))


def actual_mode_max(z, omega, p, m):
    """All one- and two-node predictors, including every choice of amplitudes."""
    n = len(z)
    b = n // m
    theta = pow(omega, b, p)
    nonzero = [(j, evaluate(v, theta, p)) for j, v in enumerate(lanes(z, m)) if any(v)]
    assert all(y for _, y in nonzero)
    nodes = [pow(omega, 2 * m * i - 1, p) for i in range(b)]
    best1 = best2 = 0
    for i, a in enumerate(nodes):
        v = [(j, y * pow(a, -j, p) % p) for j, y in nonzero]
        best1 = max(best1, max(Counter(y for _, y in v).values(), default=0))
        for c in nodes[i + 1 :]:
            ratio = c * pow(a, -1, p) % p
            # For fixed nodes the normalized observations lie on the nonvertical
            # affine graph y=amplitude1+amplitude2*x. Identical points have multiplicity.
            points = Counter((pow(ratio, j, p), y) for j, y in v)
            for (x0, y0), multiplicity in points.items():
                slopes = Counter()
                for (x, y), count in points.items():
                    if x != x0:
                        slopes[(y - y0) * pow(x - x0, -1, p) % p] += count
                best2 = max(best2, multiplicity + max(slopes.values(), default=0))
    return best1, max(best1, best2)


def run(n, p, omega):
    m = 2
    b = n // m
    rows = reduce_rows(native_basis(n, p, omega), 0.75)[:16]
    cap = 4
    assert all(energy(row) > cap for row in rows)
    signed = rows + [[-v for v in row] for row in rows]
    refs = [lanes(row, m) for row in signed]
    triple = templates(refs)
    zero = {((0, 0),) * b}
    theta = pow(omega, b, p)
    alphabet = range(-isqrt(cap), isqrt(cap) + 1)
    opts = [
        (z, evaluate(z, theta, p), energy(z))
        for z in product(alphabet, repeat=m)
        if energy(z) <= cap
    ]
    work = Counter()
    results = {}
    for name, library in [("single", set(refs)), ("zero", zero), ("triple", triple)]:
        successful = []
        for edits in range(3):
            got = set()
            count = 0
            for template in library:
                repaired = repair(template, p, omega, cap, edits, opts, work)
                count += bool(repaired)
                got.update(repaired)
            successful.append(Fraction(count, len(library)))
            results[name, edits] = got
        print(
            f"n={n}, {name} templates={len(library)}, verified words at 0/1/2 changes: "
            f"{[len(results[name, i]) for i in range(3)]}; uniform-template success {successful}"
        )
    hits = results["triple", 2]
    assert not results["single", 2] and not results["zero", 2]
    assert (len(results["triple", 1]), len(hits)) == ({32: (2, 56), 64: (0, 12)}[n])
    winner = min(results["triple", 1] or hits)
    # The exhaustive truth set is built only after selecting the words.
    checked, truth = first_shell_audit(n, p, omega)
    assert hits <= truth
    for name, library in [("single", set(refs)), ("zero", zero), ("triple", triple)]:
        nearest = {
            x: min(sum(v != u for v, u in zip(lanes(x, m), base)) for base in library)
            for x in truth
        }
        for edits in range(3):
            assert results[name, edits] == {x for x, d in nearest.items() if d <= edits}
    max_q = max(map(energy, rows))
    H = 2 * (cap + max_q)
    bounds = [cutoff(n, p, b, H, r, m) for r in (1, 2)]
    observed = [0, 0]
    for g in rows:
        z = [x - y for x, y in zip(winner, g)]
        sizes = actual_mode_max(z, omega, p, m)
        for i, v in enumerate(sizes):
            assert v <= bounds[i]
            observed[i] = max(observed[i], v)
    print(
        f"n={n}, all {len(truth)} minima audited and {checked} lower words excluded; "
        f"nonzero mode matches r=1,2 observed maxima {observed}, uniform bounds {bounds}."
    )
    print(
        f"n={n}, online charged transitions {dict(work)}; one minimum {[(i, x) for i, x in enumerate(winner) if x]}"
    )
    print(
        f"n={n}, even with no bad lanes and margin one, four times the single-mode allowance is {4 * bounds[0]} vs {b} lanes."
    )


def large_prime_control():
    n = 32
    m = 2
    b = n // m
    a = 96
    p = a**n + 1
    # Proth certificate: p=k*2^s+1, odd k<2^s, and 5^((p-1)/2)=-1 mod p.
    twopart = (p - 1) & -(p - 1)
    assert (p - 1) // twopart < twopart and pow(5, (p - 1) // 2, p) == p - 1
    f = [a, -1] + [0] * (n - 2)
    z = [1 if pow(a, 17 * i, p) % 13 < 6 else -1 for i in range(n)]
    g = [a * z[0] + z[-1]] + [a * z[i] - z[i - 1] for i in range(1, n)]
    assert not evaluate(g, a, p) and not evaluate(f, a, p)
    H = 2 * (energy(f) + energy(g))
    bounds = [cutoff(n, p, b, H, r, m) for r in (1, 2)]
    obs = actual_mode_max([x - y for x, y in zip(f, g)], a, p, m)
    assert all(v <= h < b for v, h in zip(obs, bounds))
    print(
        f"n={n}, p=96^32+1, {b} lanes, dense native guide; nonzero matches {obs}, certified bounds {bounds}."
    )


if __name__ == "__main__":
    run(32, 5953, 2840)
    run(64, 67073, 1266)
    large_prime_control()
