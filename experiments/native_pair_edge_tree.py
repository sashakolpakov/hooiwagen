"""Connect exact two-lane affine laws from different input LLL row pairs."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import isqrt

from flint import fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def physical_ball(n, cap):
    if not n:
        yield ()
        return
    r = isqrt(cap)
    for x in range(-r, r + 1):
        for other in physical_ball(n - 1, cap - x * x):
            yield (x, *other)


@dataclass
class Law:
    modular_slope: int
    modular_offset: int
    points: dict
    owners: set
    physical_slope: Fraction
    physical_offset: Fraction


def make_laws(rows, j, k, cap, p, work):
    height = isqrt(cap)
    raw = defaultdict(set)
    for i, h in combinations(range(len(rows)), 2):
        work["reference pairs inspected"] += 1
        v, w = rows[i], rows[h]
        dx, dy = (v[j] - w[j]) % p, (v[k] - w[k]) % p
        if dx and dy:
            slope = dy * pow(dx, -1, p) % p
            raw[slope, (v[k] - slope * v[j]) % p].add((i, h))
    result = []
    for (slope, offset), owners in raw.items():
        work["distinct two-lane prices"] += 1
        points = {}
        for x in range(-height, height + 1):
            y = (slope * x + offset + p // 2) % p - p // 2
            if x * x + y * y <= cap:
                points[x] = y
        # This control insists that a single edge has at least two candidates.
        if len(points) < 2:
            continue
        (x, y), (u, v) = tuple(points.items())[:2]
        alpha = Fraction(v - y, u - x)
        beta = y - alpha * x
        assert alpha and all(z == alpha * w + beta for w, z in points.items())
        assert (alpha.numerator * pow(alpha.denominator, -1, p)) % p == slope
        assert (beta.numerator * pow(beta.denominator, -1, p)) % p == offset
        result.append(Law(slope, offset, points, owners, alpha, beta))
    return result


def price_paths(rows, cap, p, root, tables, owner, work):
    """Try all simple paths from lane zero, retaining two physical root values."""
    n = len(rows[0])
    hits = {}

    def walk(path, candidates, trail, coeff, offset, A, D):
        if len(path) == n:
            work["terminal rows"] += 1
            if not A and D:
                return
            root_label = -D * pow(A, -1, p) % p if A else None
            if A == 0:
                work["zero native rows"] += 1
            for t, values in candidates:
                if root_label is not None and root_label != t % p:
                    continue
                w = tuple(values[path.index(i)] for i in range(n))
                if not any(w):
                    continue
                assert energy(w) <= cap and evaluate(w, root, p) == 0
                competitors = tuple(
                    tuple(v[path.index(i)] for i in range(n)) for _, v in candidates
                )
                hits.setdefault(w, (path, trail, competitors, A, D))
            return
        for k in sorted(set(range(n)) - set(path)):
            weight = pow(root, k, p)
            for law in tables[path[-1], k]:
                if owner is not None and owner not in law.owners:
                    continue
                work["joins priced"] += 1
                entries = []
                for t, values in candidates:
                    z = law.points.get(values[-1])
                    if z is not None and energy(values) + z * z <= cap:
                        entries.append((t, values + (z,)))
                # A prefix with fewer than two possible roots cannot be part
                # of a complete two-valued line. The transverse-law criterion
                # itself needs only one and is wider than this source arm.
                if len(entries) < 2:
                    continue
                c = law.modular_slope * coeff % p
                d = (law.modular_slope * offset + law.modular_offset) % p
                walk(
                    path + (k,),
                    entries,
                    trail + (law,),
                    c,
                    d,
                    (A + weight * c) % p,
                    (D + weight * d) % p,
                )

    r = isqrt(cap)
    walk((0,), [(t, (t,)) for t in range(-r, r + 1)], (), 1, 0, 1, 0)
    return hits


def attempt(p, root):
    n = 8
    lll = reduce_rows(native_basis(n, p, root), 0.75)
    cap = min(map(energy, lll))
    assert p > 9 * cap
    rows = [x for x in lll if energy(x) > cap][:4]
    assert len(rows) == 4
    work = Counter()
    tables = {
        (j, k): make_laws(rows, j, k, cap, p, work)
        for j in range(n)
        for k in range(n)
        if j != k
    }
    found = price_paths(rows, cap, p, root, tables, None, work)
    single_work = Counter()
    fixed = {}
    for pair in combinations(range(len(rows)), 2):
        fixed.update(price_paths(rows, cap, p, root, tables, pair, single_work))
    # The historical minimum, its rotations, and its supports are not used
    # in acquiring the menus, constructing paths, or solving the root row.
    original = [v for v in physical_ball(n, cap) if any(v) and not evaluate(v, root, p)]
    least = min(map(energy, original))
    ground = {v for v in original if energy(v) == least}
    global_pencils = set()
    for a, b in combinations(rows, 2):
        r = fmpz_mat([a, b]).rank()
        global_pencils.update(f for f in ground if fmpz_mat([a, b, f]).rank() == r)
    assert not global_pencils and not set(fixed) & ground
    assert not set(found) - set(original)
    print(
        f"n={n}, p={p}, root={root}, input LLL cap={cap}, source energies={list(map(energy, rows))}; "
        f"input edge and path work={dict(work)}, fixed-owner work={dict(single_work)}."
    )
    if not found:
        print(
            f"No word on this two-valued-path arm; independent minimum {least} ({len(ground)} words)."
        )
        return None
    target = min(found, key=lambda y: (energy(y), y))
    path, trail, competitors, A, D = found[target]
    assert energy(target) == least and not set.intersection(
        *(law.owners for law in trail)
    )
    assert all(len(law.points) >= 2 and law.physical_slope for law in trail)
    assert A and (A * target[path[0]] + D) % p == 0
    assert len(competitors) >= 2 and all(0 <= energy(v) <= cap for v in competitors)
    assert any(energy(v) < least and evaluate(v, root, p) != 0 for v in competitors)
    # Independent reconstruction of the entire rational line from its root.
    for z in competitors:
        t = Fraction(z[path[0]])
        for k, law in zip(path[1:], trail):
            t = law.physical_slope * t + law.physical_offset
            assert t == z[k]
    print(
        f"Minimum {least}, {len(set(found) & ground)}/{len(ground)} shortest words; {target} via {path}. "
        f"Edge arities {[len(law.points) for law in trail]}; complete affordable words={competitors}. "
        f"Native row {A}*t+{D} mod {p}; owners {[sorted(law.owners) for law in trail]}."
    )
    return target


if __name__ == "__main__":
    assert attempt(337, 191) is None
    assert attempt(449, 349) is not None
