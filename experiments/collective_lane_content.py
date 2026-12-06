"""Exact positive-energy lag/carry moments stratified by the Gaussian lane content."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import comb, isqrt, prod

from capped_norm_lags import accepted_bins, atom_cap, centered_weights, cycles
from flint import fmpz_mat


def norm(z):
    return z[0] ** 2 + z[1] ** 2


def associates(z):
    a, b = z
    return ((a, b), (-a, -b), (b, -a), (-b, a))


def canonical(z):
    if z == (0, 0):
        return z
    return next(w for w in associates(z) if w[0] > 0 and w[1] >= 0)


@cache
def content_join(z, w):
    a, b = z
    c, d = w
    while c or d:
        v = norm((c, d))
        r = (2 * (a * c + b * d) + v) // (2 * v)
        s = (2 * (b * c - a * d) + v) // (2 * v)
        a, b, c, d = c, d, a - r * c + s * d, b - s * c - r * d
    return canonical((a, b))


def divides(z, w):
    a, b = z
    c, d = w
    v = norm(z)
    return (a * c + b * d) % v == 0 and (a * d - b * c) % v == 0


def signed_edge(lane, next_lane, wrap):
    directed = next_lane + tuple(-c for c in next_lane)
    return sum(x * directed[(j + wrap) % 4] for j, x in enumerate(lane))


@cache
def module_join(module, anchor, digit):
    a, b = anchor
    x, y = digit
    hnf = fmpz_mat([*module, (a, b, x, y), (-b, a, -y, x)]).hnf()
    return tuple(tuple(map(int, row)) for row in hnf.tolist() if any(row))


def residue(z, modulus):
    x, y = z
    a, b = modulus
    den = norm(modulus)
    if den == 0:
        return z
    return ((a * x + b * y) % den, (a * y - b * x) % den)


def graph_key(module):
    # The replay anchors have one Gaussian-unit lane, so the projected
    # module is Z[i]. Row HNF exhibits its vertical ideal and the graph map.
    vertical = (0, 0)
    lift_one = None
    for a, b, x, y in module:
        if (a, b) == (0, 0):
            vertical = content_join(vertical, (x, y))
        elif (a, b) == (1, 0):
            lift_one = (x, y)
    assert lift_one is not None
    return vertical, residue(lift_one, vertical)


def dot_gaussian(z, w):
    return (z[0] * w[0] + z[1] * w[1], z[1] * w[0] - z[0] * w[1])


def times(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def transfer(n, lag, cap, modulus, weights, order, pins, anchor=()):
    m = n // 2
    radius = isqrt(cap)
    alphabet = [
        z for z in product(range(-radius, radius + 1), repeat=2) if norm(z) <= cap
    ]
    zero = (0, 0)
    initial = (0, 0, 0, None, None, () if anchor else zero, zero)
    table = {initial: [1] + [0] * order}
    for orbit in cycles(m, lag):
        for j, site in enumerate(orbit):
            choices = [
                z
                for z in alphabet
                if all(pins.get(site + m * k, z[k]) == z[k] for k in range(2))
            ]
            costs = [
                (z, norm(z), weights[site] * z[0] + weights[site + m] * z[1])
                for z in choices
            ]
            update = {}
            for z, cost, delta in costs:
                update[z] = [
                    [comb(a, b) * delta ** (a - b) for b in range(a + 1)]
                    for a in range(order + 1)
                ]
            new = {}
            for (
                energy,
                corr,
                residue,
                first,
                last,
                content,
                gram,
            ), moments in table.items():
                for z, cost, delta in costs:
                    if cost + energy > cap:
                        continue
                    start = first if j else z
                    value = corr
                    if j:
                        value += signed_edge(last, z, (orbit[j - 1] + lag) // m)
                    end = z
                    if j + 1 == len(orbit):
                        value += signed_edge(z, start, (site + lag) // m)
                        start = end = None
                    gram1 = gram
                    if anchor:
                        term = dot_gaussian(z, (anchor[site], anchor[site + m]))
                        gram1 = tuple(a + b for a, b in zip(gram, term))
                    state = (
                        cost + energy,
                        value,
                        (residue + delta) % modulus,
                        start,
                        end,
                        module_join(content, (anchor[site], anchor[site + m]), z)
                        if anchor
                        else content_join(content, z),
                        gram1,
                    )
                    out = new.setdefault(state, [0] * (order + 1))
                    for a, row in enumerate(update[z]):
                        out[a] += sum(x * y for x, y in zip(row, moments))
            table = new
    by_content = defaultdict(dict)
    for (e, a, r, first, last, c, gram), mom in table.items():
        assert first is None and last is None
        if e:
            by_content[(*graph_key(c), gram) if anchor else c][e, a, r, None, None] = (
                mom
            )
    return by_content


def sum_bins(by_content, order):
    result = defaultdict(lambda: [0] * (order + 1))
    for table in by_content:
        for k, row in table.items():
            out = result[k]
            for a, v in enumerate(row):
                out[a] += v
    return result


def direct(n, cap, p, modulus, weights, order, pins, anchor=()):
    # Independent content calculation enumerates all common Gaussian divisors.
    limit = cap * sum(a * a for a in anchor) if anchor else cap
    radius = isqrt(limit)
    divisors = [
        (x, y)
        for x in range(1, radius + 1)
        for y in range(radius + 1)
        if norm((x, y)) <= limit
    ]
    square_sum = sum(c * c for c in weights)
    inverse = pow(p, -1, modulus)
    result = defaultdict(lambda: [0] * (order + 1))
    native = defaultdict(set)

    def visit(word, energy):
        if len(word) < n:
            r = isqrt(cap - energy)
            site = len(word)
            choices = (pins[site],) if site in pins else range(-r, r + 1)
            for x in choices:
                if x * x <= cap - energy:
                    visit(word + (x,), energy + x * x)
            return
        if not energy:
            return
        raw = sum(a * b for a, b in zip(word, weights))
        t = (raw * inverse + modulus // 2) % modulus - modulus // 2
        if abs(t) > isqrt(energy * square_sum) // p:
            return
        m = n // 2
        blocks = list(zip(word[:m], word[m:]))
        differences = blocks
        if anchor:
            assert anchor[0] == 1 and anchor[m] == 0
            scale_real, scale_imag = blocks[0]
            differences = [
                (
                    x - scale_real * a + scale_imag * b,
                    y - scale_imag * a - scale_real * b,
                )
                for (x, y), a, b in zip(blocks, anchor[:m], anchor[m:])
            ]
        c = (
            max(
                (w for w in divisors if all(divides(w, b) for b in differences)),
                key=norm,
            )
            if any(b != (0, 0) for b in differences)
            else (0, 0)
        )
        if anchor:
            gram = tuple(
                zip(
                    *(
                        dot_gaussian(z, w)
                        for z, w in zip(blocks, zip(anchor[:m], anchor[m:]))
                    )
                )
            )
            c = (c, residue(blocks[0], c), tuple(map(sum, gram)))
        if raw % p == 0:
            native[energy].add((word, c))
        powers = [((raw - p * t) // modulus) ** i for i in range(order + 1)]
        extended = word + tuple(-z for z in word)
        for j in range(1, m):
            lag = sum(a * b for a, b in zip(word, extended[j:]))
            dest = result[j, c, energy, lag]
            for i, v in enumerate(powers):
                dest[i] += v

    visit((), 0)
    return dict(result), native


def run(n, p, omega, cap, modulus, degree, pins=None, audit=True):
    pins = {} if pins is None else pins
    weights = centered_weights(n, p, omega)
    order = 2 * degree
    assert 2 * (isqrt(cap * sum(c * c for c in weights)) // p) < modulus
    measured = {}
    margins = []
    for j in range(1, n // 2):
        tables = transfer(n, j, cap, modulus, weights, order, pins)
        content_bins = {}
        for c, table in tables.items():
            cb = accepted_bins(table, weights, p, modulus, order)
            measured.update({(j, c, e, a): v for (e, a), v in cb.items()})
            content_bins[c] = cb
        total = sum_bins(content_bins.values(), order)
        primitive = content_bins.get((1, 0), {})
        margins.append((total, primitive))

    if audit:
        other, native = direct(n, cap, p, modulus, weights, order, pins)
        assert other == measured
        if not pins and native:
            least = min(native)
            assert all(c == (1, 0) for _, c in native[least])
    if pins:
        return len(measured)
    rows = []
    survivors = []
    multipliers = [(pow(omega, j, p) + pow(omega, -j, p)) % p for j in range(1, n // 2)]
    for e in range(1, cap + 1):
        counts = []
        joint = []
        for k in (0, 1):
            lists = [
                [
                    a
                    for a in range(-e, e + 1)
                    if atom_cap(pair[k].get((e, a), ()), degree) >= 2 * n
                ]
                for pair in margins
            ]
            counts.append(prod(map(len, lists)))
            joint.append(
                [
                    row
                    for row in product(*lists)
                    if (e + sum(a * b for a, b in zip(row, multipliers))) % p == 0
                ]
            )
        rows.append(tuple(counts))
        survivors.append(joint)
    return rows, survivors


def saturated_minimum(anchor_energy, energy, key):
    # The Gaussian basis is a, (y-t*a)/g, with t lifting the graph map.
    g, rem, reading = key
    den = norm(g)
    if not den:
        return anchor_energy
    lifted = times(g, rem)
    assert all(x % den == 0 for x in lifted)
    t = tuple(x // den for x in lifted)
    # For fixed Gaussian v, minimize over u in u*a+v*(y-t*a)/g.
    # Squared perpendicular length times anchor_energy*den is the determinant below.
    det = anchor_energy * energy - norm(reading)
    assert det > 0
    best = anchor_energy
    vmax = isqrt(best * den * anchor_energy // det)
    cross = tuple(x - anchor_energy * h for x, h in zip(reading, t))
    for v in product(range(-vmax, vmax + 1), repeat=2):
        if v == (0, 0):
            continue
        cost = norm(v) * det
        if cost >= best * anchor_energy * den:
            continue
        # Real/imag coefficient of v*cross / (g*anchor_energy).
        quotient = dot_gaussian(times(v, cross), g)
        divisor = anchor_energy * den
        remainder = tuple((a + divisor // 2) % divisor - divisor // 2 for a in quotient)
        numerator = cost * den + norm(remainder)
        denominator = divisor * den
        assert numerator % denominator == 0
        best = min(best, numerator // denominator)
    return best


def relative_replay():
    n, p, omega, cap, modulus, order = 8, 193, 64, 5, 15, 2
    weights = centered_weights(n, p, omega)
    # Input-defined search at fixed cost 6, with a unit first Gaussian lane.
    entries = []
    for tail in product(range(-2, 3), repeat=n - 1):
        candidate = (1, *tail)
        if (
            candidate[n // 2] == 0
            and sum(x * x for x in candidate) == 6
            and sum(x * w for x, w in zip(candidate, weights)) % p == 0
        ):
            entries.append(candidate)
    anchor = min(entries)
    for pins in ({}, {2: 0}):
        measured = {}
        for j in range(1, n // 2):
            tables = transfer(n, j, cap, modulus, weights, order, pins, anchor)
            for key, table in tables.items():
                bins = accepted_bins(table, weights, p, modulus, order)
                measured.update({(j, key, e, a): v for (e, a), v in bins.items()})
        other, native = direct(n, cap, p, modulus, weights, order, pins, anchor)
        assert measured == other
        if pins:
            continue
        assert min(native) == 5
        assert all(0 < norm(key[0]) <= 2 for _, key in native[5])
        cells = [
            (key, v[0]) for (j, key, e, _), v in measured.items() if j == 1 and e == 5
        ]
        distinct = {key[:2] for key, _ in cells}
        foreign = sum(count for key, count in cells if not 0 < norm(key[0]) <= 2)
        total = sum(v for _, v in cells)
        print(
            f"Gaussian anchor {anchor}, grade 5: {len(distinct)} graph maps, covers {len(native[5])} minima, collectively removes {foreign}/{total} candidate records"
        )
        exact_foreign = sum(
            count for key, count in cells if saturated_minimum(6, 5, key) < 5
        )
        assert all(saturated_minimum(6, 5, key) == 5 for _, key in native[5])
        # Independent physical minima in every rational two-word span, by
        # solving each digit equation exactly after eliminating the unit lane.
        for word, key in native[5]:
            assert physical_plane_minimum(anchor, word) == saturated_minimum(6, 5, key)
        print(
            f"Exact relative-Gram and integral-saturation filter removes {exact_foreign}/{total} trial records"
        )
        assert 0 < foreign <= exact_foreign < total


def physical_plane_minimum(anchor, word):
    m = len(anchor) // 2
    a = tuple(zip(anchor[:m], anchor[m:]))
    y = tuple(zip(word[:m], word[m:]))

    def residual(z):
        return tuple(
            tuple(h - c for h, c in zip(t, times(w, z[0]))) for w, t in zip(a, z)
        )

    yy = residual(y)
    pivot = next(i for i, z in enumerate(yy) if z != (0, 0))
    best = sum(norm(w) for w in a)

    def visit(z, energy):
        nonlocal best
        if len(z) == m:
            if energy:
                zz = residual(z)
                if all(
                    times(zz[pivot], v) == times(yy[pivot], w) for w, v in zip(zz, yy)
                ):
                    best = min(best, energy)
            return
        cap = best - 1 - energy
        if cap < 0:
            return
        r = isqrt(cap)
        for w in product(range(-r, r + 1), repeat=2):
            if norm(w) <= cap:
                visit(z + (w,), energy + norm(w))

    visit((), 0)
    return best


def check_foreign_planes(p, omega, bounds):
    answers = []
    for j, upper in enumerate(bounds, start=1):
        values = [p * p]
        for v in range(1, isqrt(upper) + 1):
            u = (-v * pow(omega, j, p) + p // 2) % p - p // 2
            values.append(u * u + v * v)
        answers.append(min(values))
    assert answers == bounds
    print(f"p={p}: equal mixed module and Gram, native plane squared minima {answers}")


if __name__ == "__main__":
    from gaussian_band_norm import lift, profile_from_lags

    # The exploration selected this modulus because content removes the last
    # false grade-four candidate. The terminal lift takes its norm from the DP.
    case = (8, 193, 64, 5, 15, 0)
    rows, survivors = run(*case)
    assert rows[3] == (125, 100) and survivors[3] == [[(-2, -1, -1)], []]
    assert not any(pair[1] for pair in survivors[:4])
    assert len(survivors[4][1]) == 2
    actual = [lift(profile_from_lags(8, 5, row), 193, 64, 2) for row in survivors[4][1]]
    assert sum(x is not None for x in actual) == 1
    print(
        "n=8 p=193, degree-zero moments, grade-four tuples 125 -> 100; admissible norm profiles 1 -> 0"
    )
    print(
        f"Two grade-five profiles, shortest native word {next(x for x in actual if x is not None)}"
    )
    for case in [(8, 337, 191, 6, 11, 2), (8, 97, 8, 5, 13, 1)]:
        rows, _ = run(*case)
        bins = run(*case, pins={0: 0, 3: 1})
        print(
            f"p={case[1]}: independent exhaustive checks of all moment vectors and {bins} nonempty pinned bins"
        )

    relative_replay()
    check_foreign_planes(193, 64, [10, 82])
    check_foreign_planes(257, 2, [5, 17])
