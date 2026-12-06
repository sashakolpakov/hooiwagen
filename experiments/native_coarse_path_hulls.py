"""Exact target pricing with interval and congruence cuts on a coarse energy DAG.

Run this file directly for deterministic exhaustive and native-shell replays.
An exhausted resource cap reports unknown. Empty is an exact certificate.
"""

from dataclasses import dataclass
from math import gcd

from native_coarse_interval import StateCap, brute_words, digit_steps, live_pass, successors


@dataclass(frozen=True)
class Hull:
    lo: int
    hi: int
    residue: int
    stride: int
    paths: int = 1

    def shift(self, delta):
        return Hull(self.lo + delta, self.hi + delta, self.residue + delta,
                    self.stride, self.paths)

    def reverse(self, total):
        return Hull(total - self.hi, total - self.lo, total - self.residue,
                    self.stride, self.paths)

    def merge(self, other):
        step = gcd(self.stride, other.stride, self.residue - other.residue)
        return Hull(min(self.lo, other.lo), max(self.hi, other.hi),
                    self.residue, step, self.paths + other.paths)

    def count(self):
        return (self.hi - self.lo) // self.stride + 1 if self.stride else 1

    def has(self, value):
        if not self.lo <= value <= self.hi:
            return False
        if self.stride == 0:
            return value == self.residue
        return (value - self.residue) % self.stride == 0


def intersect(a, b):
    """Intersect bounded progressions, including singletons of stride zero."""
    lo, hi = max(a.lo, b.lo), min(a.hi, b.hi)
    if lo > hi:
        return None
    if a.stride == 0:
        return Hull(a.residue, a.residue, a.residue, 0) if b.has(a.residue) else None
    if b.stride == 0:
        return Hull(b.residue, b.residue, b.residue, 0) if a.has(b.residue) else None
    common = gcd(a.stride, b.stride)
    difference = b.residue - a.residue
    if difference % common:
        return None
    modulus = b.stride // common
    step = a.stride * modulus
    offset = difference // common * pow(a.stride // common, -1, modulus) % modulus
    residue = a.residue + offset * a.stride
    first = lo + (residue - lo) % step
    if first > hi:
        return None
    last = hi - (hi - residue) % step
    return Hull(first, last, first, step if last != first else 0)


def add(table, key, value):
    table[key] = table[key].merge(value) if key in table else value


def coarse_graph(weights, p, r, B, Q, *, generated_cap=None, live_cap=None):
    """Use every dyadic guard through Q, then add a closing error to one sink."""
    if p < 2 or B < 0 or Q <= 0 or Q & (Q - 1):
        raise ValueError("require p >= 2, nonnegative budget, and positive dyadic scale")
    old = None
    scale = 1
    while True:
        steps = digit_steps(weights, p, B, scale)
        old, _ = live_pass(steps, p, r % p, 1, B, scale, old, True,
                           generated_cap=generated_cap, live_cap=live_cap)
        if not old[0]:
            return []
        if scale == Q:
            break
        scale *= 2

    edges = []
    for i, row in enumerate(steps):
        edges.append([(source, dest, digit, error)
                      for source in old[i]
                      for digit, error, dest in successors(source, row, B, Q)
                      if dest in old[i + 1]])
    modulus = Q * p
    edges.append([(source, None, None,
                   (p * source[1] - Q * (r % p) + modulus // 2) % modulus - modulus // 2)
                  for source in old[-1]])
    return edges


def descriptors(edges):
    zero = Hull(0, 0, 0, 0)
    prefix = [{(0, 0): zero}]
    for layer in edges:
        out = {}
        for source, dest, _, weight in layer:
            if source in prefix[-1]:
                add(out, dest, prefix[-1][source].shift(weight))
        prefix.append(out)
    suffix = [{} for _ in prefix]
    suffix[-1] = {None: zero}
    for i in reversed(range(len(edges))):
        for source, dest, _, weight in edges[i]:
            if dest in suffix[i + 1]:
                add(suffix[i], source, suffix[i + 1][dest].shift(weight))
    return prefix, suffix


def peel(edges, total):
    """Retain every path of the named score, recutting edges until stable."""
    counts = []
    while True:
        prefix, suffix = descriptors(edges)
        valid = []
        for left, right in zip(prefix, suffix):
            layer = {}
            for node in left.keys() & right.keys():
                domain = intersect(left[node], right[node].reverse(total))
                if domain is not None:
                    layer[node] = domain
            valid.append(layer)
        if not valid[0] or not valid[-1]:
            return [], [], counts

        new = []
        for i, layer in enumerate(edges):
            new.append([(a, b, d, w) for a, b, d, w in layer
                        if a in valid[i] and b in valid[i + 1]
                        and intersect(valid[i][a], valid[i + 1][b].shift(-w)) is not None])
        counts.append(sum(map(len, new)))
        if new == edges:
            return new, valid, counts
        edges = new


class PrefixValueCap(Exception):
    def __init__(self, total, count):
        self.total, self.count = total, count
        super().__init__(f"target {total} has {count} candidate prefix values")


def solve_total(edges, total, *, candidate_cap=None):
    edges, valid, counts = peel(edges, total)
    if not edges:
        return None, counts, 0
    size = sum(domain.count() for layer in valid for domain in layer.values())
    if candidate_cap is not None and size > candidate_cap:
        raise PrefixValueCap(total, size)
    states = {(0, 0): {0: ()}}
    for i, layer in enumerate(edges):
        nxt = {}
        for source, dest, digit, weight in layer:
            if source not in states:
                continue
            out = nxt.setdefault(dest, {})
            for score, word in states[source].items():
                shifted = score + weight
                if valid[i + 1][dest].has(shifted):
                    out.setdefault(shifted, word if digit is None else word + (digit,))
        states = nxt
    return states.get(None, {}).get(total), counts, size


def solve(weights, p, r, B, Q, *, generated_cap=None, live_cap=None,
          candidate_cap=None):
    """Return a witness and a report with status found, empty, or unknown.

    The optional candidate cap bounds the total number of possible prefix
    values in one named-target pass. Other targets still run after a capped pass.
    """
    try:
        edges = coarse_graph(weights, p, r, B, Q, generated_cap=generated_cap, live_cap=live_cap)
    except StateCap as cap:
        return None, {"status": "unknown", "cap": str(cap)}
    if not edges:
        return None, {"status": "empty", "coarse_empty": True}
    root = descriptors(edges)[0][-1][None]
    step = p * Q
    report = dict(status="empty", edges=sum(map(len, edges)), coarse_paths=root.paths,
                  totals=[], capped_totals=[])
    for total in range(root.lo + (-root.lo) % step, root.hi + 1, step):
        try:
            word, counts, size = solve_total(edges, total, candidate_cap=candidate_cap)
        except PrefixValueCap as cap:
            report["status"] = "unknown"
            report["capped_totals"].append((total, cap.count))
            continue
        report["totals"].append((total, counts, size))
        if word is not None:
            assert sum(t * t for t in word) == B
            assert (sum(a * t for a, t in zip(weights, word)) - r) % p == 0
            report["status"] = "found"
            return word, report
    return None, report


def checks():
    from random import Random
    rng = Random(1809)
    for _ in range(160):
        n = rng.randrange(1, 7)
        p = rng.choice((7, 13, 16, 17, 29, 97))
        B = rng.randrange(7)
        weights = [rng.randrange(-p, p) for _ in range(n)]
        target, scale = rng.randrange(p), 2 ** rng.randrange(5)
        word, report = solve(weights, p, target, B, scale)
        hits = {x for x in brute_words(n, B, True)
                if (sum(a * t for a, t in zip(weights, x)) - target) % p == 0}
        assert report["status"] == ("found" if hits else "empty")
        assert (word in hits) if hits else (word is None)

    for n, p, omega, budget in [(8, 337, 191, 6), (16, 65537, 2, 5),
                                (16, 97, 19, 3), (8, 113, 35, 5)]:
        assert pow(omega, n, p) == p - 1
        weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
        for B in (budget - 1, budget):
            hits = {x for x in brute_words(n, B, True)
                    if sum(a * t for a, t in zip(weights, x)) % p == 0}
            for Q in (4, 16, 64):
                word, report = solve(weights, p, 0, B, Q)
                assert report["status"] == ("found" if hits else "empty")
                assert (word in hits) if hits else (word is None)
                print(n, p, B, Q, report, "hit", word)

    weights = [pow(191, i, 337) for i in range(8)]
    for cap in ({"generated_cap": 0}, {"live_cap": 0}, {"candidate_cap": 0}):
        assert solve(weights, 337, 0, 6, 16, **cap)[1]["status"] == "unknown"
    weights = [2 ** i for i in range(16)]
    assert solve(weights, 65537, 0, 4, 4, candidate_cap=0)[1]["status"] == "empty"
    print("160 exhaustive targets, four native fixtures, and capped outcomes passed")


if __name__ == "__main__":
    checks()
