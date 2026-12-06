"""Decode native one-mode amplitudes from two lanes and synchronize overlapping predictions."""

from collections import Counter, defaultdict
from itertools import permutations, product
from math import isqrt
from random import Random

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_relative_mode_agreement import (
    first_shell_audit,
    lanes,
    physical,
    repair,
    templates,
)


def short_words(m, B):
    def go(a, rem):
        if len(a) == m:
            yield a
            return
        u = isqrt(rem)
        for x in range(-u, u + 1):
            yield from go(a + (x,), rem - x * x)

    return list(go((), B))


def rotation(x, t):
    m = len(x)
    out = [0] * m
    for i, v in enumerate(x):
        k = (t + i) % (2 * m)
        out[k % m] = v if k < m else -v
    return tuple(out)


class SeedDecoder:
    def __init__(self, n, m, p, omega, cap):
        self.n = n
        self.m = m
        self.p = p
        self.omega = omega
        self.b = n // m
        D = 1
        while D < self.b and p ** (2 * D) < (9 * cap) ** n:
            D *= 2
        assert D < self.b
        self.D = D
        self.d = n // D
        self.cap = cap
        self.lookup = {}
        self.work = Counter()
        # Finite replay backend for the two named B(a) calls. There are
        # 13 or 89 actual bounded words, independently of the prime size.
        for dimension, power in [(m, self.b), (self.d, D)]:
            small = short_words(dimension, cap)
            row = {evaluate(w, pow(omega, power, p), p): w for w in small}
            assert len(row) == len(small)
            self.lookup[dimension] = row

    def seeds(self, g, a, pilot_readings=None):
        p = self.p
        theta = pow(self.omega, self.b, p)
        beta = pow(self.omega, a, p)
        lanes_per_class = self.b // self.D
        found = set()
        for k in range(self.b):
            for j in range(k % self.D, k, self.D):
                step = a * ((k - j) // self.D)
                residue = (g[k] - pow(beta, k - j, p) * g[j]) % p
                self.work["pair queries"] += 1
                h = self.lookup[self.d].get(residue)
                if h is None:
                    continue
                if any(
                    v and i % lanes_per_class not in (0, step % lanes_per_class)
                    for i, v in enumerate(h)
                ):
                    continue
                left = tuple(-v for v in rotation(h, -step)[::lanes_per_class])
                right = h[::lanes_per_class]
                c = (evaluate(left, theta, p) - g[j]) * pow(beta, -j, p) % p
                assert (g[k] + c * pow(beta, k, p)) % p == evaluate(right, theta, p)
                found.add(c)
                if pilot_readings is not None:
                    pilot_readings.add((j, evaluate(left, theta, p)))
                    pilot_readings.add((k, evaluate(right, theta, p)))
                self.work["accepted pairs"] += 1
        return found

    def losses(self, values):
        return tuple(self.lookup[self.m].get(v) for v in values)

    def affine_values(self, g, a, c):
        beta = pow(self.omega, a, self.p)
        return tuple((v + c * pow(beta, j, self.p)) % self.p for j, v in enumerate(g))

    def prices(self, data):
        acquired = []
        self.work.clear()
        for g in data:
            kept = set()
            for a in range(-1, 2 * self.n - 1, 2 * self.m):
                for c in self.seeds(g, a):
                    self.work["amplitudes"] += 1
                    row = self.losses(self.affine_values(g, a, c))
                    if sum(v is not None for v in row) > self.D:
                        kept.add(row)
            acquired.append(kept)
        raw = sum(v in self.lookup[self.m] for g in data for v in g)
        print(
            f"n={self.n}, D={self.D}, labellable raw entries={raw}, "
            f"total long tables={sum(map(len, acquired))}, {dict(self.work)}"
        )
        return acquired

    def close_class(self, blocks, j0):
        # Entire class is erased, including any already correct lane in it.
        known = tuple(
            (0,) * self.m if j % self.D == j0 else z for j, z in enumerate(blocks)
        )
        prefix = physical(known)
        residual = (
            -evaluate(prefix, self.omega, self.p)
            * pow(self.omega, -j0, self.p)
            % self.p
        )
        fill = self.lookup[self.d].get(residual)
        if fill is None:
            return None
        x = list(prefix)
        x[j0 :: self.D] = fill
        if not 0 < energy(x) <= self.cap:
            return None
        assert not evaluate(x, self.omega, self.p)
        return tuple(x)


def run(n, p, omega):
    B = 4
    m = 2
    b = n // m
    rows = reduce_rows(native_basis(n, p, omega), 0.75)[:16]
    old = [lanes(x, m) for x in rows] + [lanes([-v for v in x], m) for x in rows]
    rng = Random(20261204)
    data = []
    for ref in old:
        mode = pow(omega, 2 * m * rng.randrange(b) - 1, p)
        c = rng.randrange(p // 4, 3 * p // 4)
        data.append(
            tuple(
                (evaluate(z, pow(omega, b, p), p) + c * pow(mode, j, p)) % p
                for j, z in enumerate(ref)
            )
        )
    decoder = SeedDecoder(n, m, p, omega, B)
    rec = decoder.prices(data)
    for x, S in zip(old, rec):
        x = tuple(z if energy(z) <= B else None for z in x)
        assert S == {x}
    physical_rows = set.union(*rec)
    assert all(None not in x for x in physical_rows)
    pool = templates(physical_rows)
    opts = [(z, evaluate(z, pow(omega, b, p), p), energy(z)) for z in short_words(m, B)]
    results = set()
    hits = 0
    work = defaultdict(int)
    for h in pool:
        found = repair(h, p, omega, B, 2, opts, work)
        results |= found
        hits += bool(found)
    assert len(results) == ({32: 56, 64: 12}[n])
    print(
        "n",
        n,
        "calibrated templates",
        len(pool),
        "winners",
        hits,
        "distinct",
        len(results),
    )
    control = [tuple(rng.randrange(p) for _ in range(b)) for _ in old]
    empty = decoder.prices(control)
    assert not any(empty)


def synchronized(source, exponents, decoder, use_edges):
    """Three written modes. Each equality edge uses the parent's actual affordable reading."""
    b = decoder.b
    p = decoder.p
    powers = [[pow(decoder.omega, a * j, p) for j in range(b)] for a in exponents]
    seeds = [decoder.seeds(row, a) for row, a in zip(source, exponents)]
    labels = {}
    tried = set()
    out = set()
    work = Counter()

    def values(i, c):
        if (i, c) not in labels:
            labels[i, c] = decoder.affine_values(source[i], exponents[i], c)
        return labels[i, c]

    def finish(cs):
        cs = tuple(cs)
        if cs in tried:
            return
        tried.add(cs)
        tables = [values(i, c) for i, c in enumerate(cs)]
        problems = set()
        row = []
        for j, (x, y, z) in enumerate(zip(*tables)):
            winner = x if x == y or x == z else y if y == z else None
            block = decoder.lookup[decoder.m].get(winner)
            if block is None:
                problems.add(j % decoder.D)
                if len(problems) > 1:
                    return
            row.append(block)
        for j0 in problems or range(decoder.D):
            work["class decodes"] += 1
            x = decoder.close_class(row, j0)
            if x is not None:
                out.add(x)

    def advance(order, cs):
        if len(cs) == 3:
            finish([cs[i] for i in range(3)])
            return
        child = order[len(cs)]
        options = set()
        for parent, c in cs.items():
            for j, v in enumerate(values(parent, c)):
                work["edge probes"] += 1
                if v in decoder.lookup[decoder.m]:
                    options.add(
                        (v - source[child][j]) * pow(powers[child][j], -1, p) % p
                    )
        for c in options:
            advance(order, cs | {child: c})

    if use_edges:
        for order in permutations(range(3)):
            for c in seeds[order[0]]:
                advance(order, {order[0]: c})
    else:
        for cs in product(*(s | {0} for s in seeds)):
            finish(cs)
    return out, seeds, len(tried), dict(work)


def star(source, exponents, decoder):
    """Start every supplier at the same recovered pilot. Retain all affordable output choices."""
    pilots = set()
    for g, a in zip(source, exponents):
        decoder.seeds(g, a, pilots)
    work = Counter()
    out = set()
    for anchor, value in pilots:
        choices = [set() for _ in range(decoder.b)]
        for g, a in zip(source, exponents):
            power = pow(decoder.omega, a * anchor, decoder.p)
            c = (value - g[anchor]) * pow(power, -1, decoder.p) % decoder.p
            for j, block in enumerate(decoder.losses(decoder.affine_values(g, a, c))):
                if block is not None:
                    choices[j].add(block)
        for missing in range(decoder.D):
            outside = [j for j in range(decoder.b) if j % decoder.D != missing]
            if not all(choices[j] for j in outside):
                continue
            for row in product(*(choices[j] for j in outside)):
                work["tuples"] += 1
                if sum(energy(block) for block in row) > decoder.cap:
                    continue
                blocks = [None] * decoder.b
                for j, block in zip(outside, row):
                    blocks[j] = block
                work["class decodes"] += 1
                word = decoder.close_class(blocks, missing)
                if word is not None:
                    out.add(word)
    return out, len(pilots), dict(work)


def sync_control():
    # Planted test of synchronization and a whole missing subfield class.
    # The solver below receives only the raw supplier arrays and three modes.
    n, p, omega, m, B = 32, 5953, 2840, 1, 4
    decoder = SeedDecoder(n, m, p, omega, B)
    target = tuple(int(i in (0, 5, 16, 19)) for i in range(n))
    outside = {i for i in range(n) if i % decoder.D}
    good = [outside - {19}, outside - {5}, {1, 5, 19}]
    exponents = [-1, 1, 3]
    rng = Random(4242)
    cs = [rng.randrange(p // 4, 3 * p // 4) for _ in exponents]
    source = []
    for i, a in enumerate(exponents):
        g = []
        for j in range(n):
            if j in good[i]:
                val = target[j] % p
            else:
                val = rng.randrange(p)
                while val in decoder.lookup[m]:
                    val = rng.randrange(p)
            g.append((val - cs[i] * pow(omega, a * j, p)) % p)
        source.append(tuple(g))
    base, seeds, trials_base, work_base = synchronized(
        source, exponents, decoder, False
    )
    actual, _, trials_sync, work_sync = synchronized(source, exponents, decoder, True)
    star_words, num_pilots, star_work = star(source, exponents, decoder)
    assert [c in s for c, s in zip(cs, seeds)] == [True, True, False]
    assert target in actual and target in star_words and target not in base
    assert sum(target[j] != 0 for j in range(0, n, decoder.D)) == 2
    _, truth = first_shell_audit(n, p, omega)
    assert actual <= truth and base <= truth and star_words <= truth
    print(
        f"planted n=32: direct-only {len(base)} minima, {trials_base} assignments, {work_base}; "
        f"synchronized {len(actual)} minima, {trials_sync} assignments, {work_sync}; "
        f"planted amplitudes directly seeded {[c in s for c, s in zip(cs, seeds)]}."
    )
    print(
        f"completed one class of {n // decoder.D} missing lanes containing two nonzero digits; "
        f"full-field/cell dictionaries contain {len(decoder.lookup[decoder.m])}/{len(decoder.lookup[decoder.d])} words."
    )
    print(f"single-pilot lists: {len(star_words)} minima, {num_pilots} distinct pilots, {star_work}")


if __name__ == "__main__":
    for config in [(32, 5953, 2840), (64, 67073, 1266)]:
        run(*config)
    sync_control()
