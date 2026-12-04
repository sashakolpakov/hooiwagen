"""Dyadic refinement with a bounded number of groups per layer.

A word's feature over F2 consists of a constant and additive digit readings.
No linear functional selecting the word is supplied. A negative result after
dropping groups is inconclusive. Run this file for exhaustive small audits.
"""
from random import Random

from native_coarse_interval import brute_words, digit_steps, live_pass, successors


class BinarySpan:
    def __init__(self):
        self.pivots = {}

    def add(self, value):
        while value:
            index = value.bit_length() - 1
            if index not in self.pivots:
                self.pivots[index] = value
                return True
            value ^= self.pivots[index]
        return False

    def rows(self):
        return self.pivots.values()


def shift(row, digit_bits):
    # The low bit homogenizes the affine concatenation of digit readings.
    return row ^ (digit_bits if row & 1 else 0)


def feature_spaces(steps, live, budget, scale, readings):
    """Each group's space is the span of terminal observations on paths through it."""
    prefixes = [{} for _ in live]
    initial = BinarySpan()
    initial.add(1)
    prefixes[0][(0, 0)] = initial
    for i, row in enumerate(steps):
        for state, basis in prefixes[i].items():
            for digit, _, dest in successors(state, row, budget, scale):
                if dest in live[i+1]:
                    child = prefixes[i+1].setdefault(dest, BinarySpan())
                    bits = readings[i][digit] << 1
                    for vector in basis.rows():
                        child.add(shift(vector, bits))

    suffixes = {state: initial for state in live[-1]}
    groups = [{} for _ in live]
    for i in range(len(steps), -1, -1):
        for state, suffix in suffixes.items():
            combined = BinarySpan()
            for left in prefixes[i][state].rows():
                for right in suffix.rows():
                    # Bilinear extension of (1,u),(1,v) -> (1,u+v).
                    combined.add((left if right & 1 else 0)
                                 ^ ((right & ~1) if left & 1 else 0))
            groups[i][state] = combined
        if i:
            previous = {}
            for state in live[i-1]:
                basis = BinarySpan()
                for digit, _, dest in successors(state, steps[i-1], budget, scale):
                    if dest in suffixes:
                        bits = readings[i-1][digit] << 1
                        for vector in suffixes[dest].rows():
                            basis.add(shift(vector, bits))
                previous[state] = basis
            suffixes = previous
    return groups


def peel(groups, layers):
    """Keep every group distinguished by a functional active on <= layers groups."""
    available = sorted(groups)
    selected = set()
    for _ in range(layers):
        span = BinarySpan()
        remaining = []
        for key in available:
            grew = False
            for vector in groups[key].rows():
                grew = span.add(vector) or grew
            if grew:
                selected.add(key)
            else:
                remaining.append(key)
        if len(remaining) == len(available):
            break
        available = remaining
    return selected


def blind_search(weights, p, target, budget, readings, layers):
    if layers < 1 or budget < 0 or p < 2:
        raise ValueError("invalid search parameters")
    n = len(weights)
    live = None
    scale = 1
    omitted = False
    info = {"width_before": 0, "width_after": 0, "omitted": 0, "passes": 0}
    while True:
        steps = digit_steps(weights, p, budget, scale)
        live, _ = live_pass(steps, p, target % p, 1, budget, scale, live, True)
        info["passes"] += 1
        info["width_before"] = max(info["width_before"], max(map(len, live)))
        if not live[0]:
            return ("unknown" if omitted else "empty"), None, info
        if scale >= 4 * min(n, budget) * p:
            # Every integer lift in a terminal cell has the same residue here.
            state = (0, 0)
            word = []
            for i, row in enumerate(steps):
                digit, state = next((digit, dest) for digit, _, dest in
                                    successors(state, row, budget, scale)
                                    if dest in live[i+1])
                word.append(digit)
            assert sum(x*x for x in word) == budget
            assert (sum(x*w for x, w in zip(word, weights)) - target) % p == 0
            return "found", tuple(word), info
        groups = feature_spaces(steps, live, budget, scale, readings)
        chosen = [peel(layer, layers) for layer in groups]
        dropped = sum(len(before) - len(after) for before, after in zip(live, chosen))
        info["omitted"] += dropped
        omitted |= dropped > 0
        info["width_after"] = max(info["width_after"], max(map(len, chosen)))
        live = chosen
        scale *= 2


def coordinate_readings(n, budget):
    from math import isqrt
    radius = isqrt(budget)
    return [{a: (1 << i) if a % 2 else 0 for a in range(-radius, radius+1)}
            for i in range(n)]


def audit():
    rng = Random(2031)
    tests = 0
    for _ in range(30):
        n, p, budget = rng.randrange(2, 5), 17, rng.randrange(1, 6)
        weights = [rng.randrange(-p, p) for _ in range(n)]
        target, scale = rng.randrange(p), 2**rng.randrange(1, 6)
        readings = coordinate_readings(n, budget)
        steps = digit_steps(weights, p, budget, scale)
        live, _ = live_pass(steps, p, target, 1, budget, scale, None, True)
        if not live[0]:
            continue
        spaces = feature_spaces(steps, live, budget, scale, readings)
        direct = [{} for _ in live]
        for word in brute_words(n, budget, True):
            cost, t, feature = 0, 0, 1
            path = [(0, 0)]
            for i, digit in enumerate(word):
                _, price, z, _ = next(entry for entry in steps[i] if entry[0] == digit)
                cost, t = cost + price, (t + z) % scale
                path.append((cost, t))
                feature ^= readings[i][digit] << 1
            if all(key in allowed for key, allowed in zip(path, live)):
                for layer, key in zip(direct, path):
                    layer.setdefault(key, set()).add(feature)
        for i, groups in enumerate(spaces):
            assert set(groups) == set(direct[i])
            kept = peel(groups, 2)
            for mask in range(1 << (n+1)):
                def marked(v):
                    return (v & mask).bit_count() % 2
                actual = {key for key, vals in direct[i].items() if any(map(marked, vals))}
                computed = {key for key, span in groups.items() if any(map(marked, span.rows()))}
                assert actual == computed
                assert len(actual) > 2 or actual <= kept
            tests += 1
    print("exhaustive group-space and hidden-functional layer checks", tests)

    for n, p, root, energy in [(8, 337, 191, 6), (16, 97, 19, 3)]:
        weights = [pow(root, i, p) for i in range(n)]
        readings = coordinate_readings(n, energy)
        unrestricted = set(w for w in brute_words(n, energy, True)
                           if sum(a*b for a,b in zip(weights,w)) % p == 0)
        assert unrestricted
        found = False
        for layers in (1, 2, 4, 8):
            status, word, info = blind_search(weights, p, 0, energy, readings, layers)
            assert status != "empty"
            if status == "found":
                assert word in unrestricted
                print("native", n, p, "energy", energy, "peels", layers,
                      "word", word, info)
                found = True
                break
        assert found


if __name__ == "__main__":
    audit()
