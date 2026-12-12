"""Classical source counts and physical unranking for a blind scalar prime check."""

from functools import lru_cache
from itertools import combinations
from math import lcm


def center(value, p):
    return (value + p // 2) % p - p // 2


def lifetime(value):
    magnitude = abs(value)
    return (magnitude & -magnitude).bit_length() - 1, magnitude.bit_length() - 1


def profile(weights, scalar, p):
    signed = [center(scalar * w, p) for w in weights]
    lives = [lifetime(w) for w in signed]
    width = max(sum(lo <= j < hi for lo, hi in lives) for j in range(p.bit_length()))
    order = sorted(range(len(weights)), key=lambda i: (lives[i][0], i))
    seen = set()
    frontier = 0
    for i in order:
        seen.add(i)
        frontier = max(frontier, sum((a in seen) != (a + 1 in seen)
                                     for a in range(len(weights) - 1)))
    return width, frontier, signed


def floor_sum(n, modulus, slope, intercept):
    """Sum floor((slope*i + intercept)/modulus) over 0 <= i < n."""
    value = 0
    while True:
        slope_quotient, slope = divmod(slope, modulus)
        intercept_quotient, intercept = divmod(intercept, modulus)
        value += slope_quotient * (n * (n - 1) // 2) + intercept_quotient * n
        height = slope * n + intercept
        if height < modulus:
            return value
        n, intercept = divmod(height, modulus)
        modulus, slope = slope, modulus


def best_fraction(ratio, denom_bound, p):
    """Find the least magnitude odd numerator, with positive odd denominator."""
    n = (denom_bound + 1) // 2
    const = (ratio - 1) * pow(2, -1, p) % p

    def nonempty(bound):
        low = -((bound + 1) // 2)
        high = (bound - 1) // 2
        return (floor_sum(n, p, -ratio, high - const)
                > floor_sum(n, p, -ratio, low - 1 - const))

    right = p // 2
    if not nonempty(right):
        return None
    left = 0
    while right - left > 1:
        mid = (left + right) // 2
        if nonempty(mid):
            right = mid
        else:
            left = mid
    for a in (-right, right):
        denom = a * pow(ratio, -1, p) % p
        if denom <= denom_bound and denom % 2 and a % 2:
            return a, denom
    raise ArithmeticError("floor count gave no witness")


def check_fractions():
    checked = 0
    for p in (5, 7, 17, 31, 97):
        for bound in range(1, p, 2):
            for ratio in range(1, p):
                brute = []
                for denom in range(1, bound + 1, 2):
                    a = center(denom * ratio, p)
                    if a % 2:
                        brute.append((abs(a), a, denom))
                want = min(brute)[1:] if brute else None
                assert best_fraction(ratio, bound, p) == want
                checked += 1
    return checked


def reconstruction_control():
    p = 65537
    intended = [3, 5 << 3, 3 << 6, 7 << 8, 3 << 12]
    weights = [541 * a % p for a in intended]
    length = p.bit_length()
    assert all(lifetime(a)[0] < lifetime(a)[1] for a in intended)
    actual_width = profile(weights, pow(541, -1, p), p)[0]
    guesses = 0
    fraction_trials = 0
    tested = 0
    for anchor in range(len(weights)):
        others = [i for i in range(len(weights)) if i != anchor]
        for anchor_length in range(2, length + 1):
            for anchor_start in range(length):
                guesses += 1
                fractions = {}
                for i in others:
                    options = []
                    for j in range(length):
                        ratio = (pow(2, anchor_start - j, p) * weights[i]
                                 * pow(weights[anchor], -1, p)) % p
                        fraction_trials += 1
                        pair = best_fraction(ratio, min(p - 1, 2**anchor_length - 1), p)
                        if pair:
                            a, denom = pair
                            options.append((abs(a), j, a, denom))
                    if options:
                        fractions[i] = min(options)[-1]
                for count in range(2):
                    for omitted in combinations(others, count):
                        keep = [i for i in others if i not in omitted]
                        if not all(i in fractions for i in keep):
                            continue
                        denom = lcm(*(fractions[i] for i in keep))
                        scalar = 2**anchor_start * denom * pow(weights[anchor], -1, p) % p
                        tested += 1
                        width, _, output = profile(weights, scalar, p)
                        if width <= 1:
                            assert width <= actual_width
                            return guesses, fraction_trials, tested, scalar, output
    raise AssertionError("width-one reconstruction failed")


def omission_control():
    """One tested anchor guess in a controlled instance with a wrong ratio."""
    p = 251
    intended = [5, 9, 28, 120]
    weights = [37 * x % p for x in intended]
    denominators = []
    for w in weights[1:]:
        options = []
        for j in range(p.bit_length()):
            ratio = w * pow(weights[0], -1, p) * pow(2, -j, p) % p
            pair = best_fraction(ratio, 7, p)
            if pair:
                a, denom = pair
                options.append((abs(a), j, a, denom))
        denominators.append(min(options)[-1])
    tested = []
    for omitted in [None, *range(len(denominators))]:
        c0 = lcm(*(v for i, v in enumerate(denominators) if i != omitted))
        b = c0 * pow(weights[0], -1, p) % p
        width, frontier, actual = profile(weights, b, p)
        tested.append((width, frontier, b, actual))
    assert denominators == [7, 5, 1]
    assert tested[0][0] == 4 and min(tested)[0] == 2
    assert min(tested)[-1] == intended
    return denominators, [entry[0] for entry in tested]


def singleton_scan(weights, p):
    tried = {sign * 2**j * pow(w, -1, p) % p for w in weights
             for j in range(p.bit_length()) for sign in (-1, 1)}
    scalar = min(tried, key=lambda b: (*profile(weights, b, p)[:2], b))
    return scalar, len(tried)


class CarryTable:
    """One carry lift, with exact conditional min-plus counts."""

    def __init__(self, signed, rhs, alphabet_bound, exclude_zero):
        self.dimension = len(signed)
        self.signed = signed
        self.alphabet_bound = alphabet_bound
        self.exclude_zero = exclude_zero
        self.digit_trials = 0
        self.lives = [lifetime(v) for v in signed]
        width = max(abs(rhs).bit_length(), max(abs(v).bit_length() for v in signed))
        self.events = []
        self.target_bits = [(1 if rhs >= 0 else -1) * (abs(rhs) >> j & 1)
                            for j in range(width)]
        for j in range(width):
            self.events.append(("start", j, None))
            for i, (lo, _) in enumerate(self.lives):
                if lo == j:
                    self.events.append(("digit", j, i))
            self.events.append(("end", j, None))

        @lru_cache(maxsize=None)
        def minimum(pos, subtotal, opened, nonzero):
            if pos == len(self.events):
                if not subtotal and not opened and (nonzero or not self.exclude_zero):
                    return 0, 1
                return None, 0
            best, count = None, 0
            for action, new_state, local in self.transitions(pos, subtotal, opened, nonzero):
                if action is not None:
                    self.digit_trials += 1
                subcost, subcount = minimum(*new_state)
                if subcount:
                    total = local + subcost
                    if best is None or total < best:
                        best, count = total, subcount
                    elif total == best:
                        count += subcount
            return best, count

        self.minimum = minimum
        self.root = (0, 0, (), False)
        self.optimum, self.count = minimum(*self.root)

    def transitions(self, pos, subtotal, opened, nonzero):
        event, bit, i = self.events[pos]
        if event == "start":
            for index, val in opened:
                w = self.signed[index]
                if abs(w) >> bit & 1:
                    subtotal += val if w > 0 else -val
            yield None, (pos + 1, subtotal, opened, nonzero), 0
        elif event == "end":
            adjusted = subtotal - self.target_bits[bit]
            if adjusted % 2 == 0:
                later = tuple(pair for pair in opened if self.lives[pair[0]][1] > bit)
                yield None, (pos + 1, adjusted // 2, later, nonzero), 0
        else:
            for val in range(-self.alphabet_bound, self.alphabet_bound + 1):
                later = opened + ((i, val),) if self.lives[i][1] > bit else opened
                contribution = val if self.signed[i] > 0 else -val
                yield (i, val), (pos + 1, subtotal + contribution, later,
                                 nonzero or val != 0), val * val

    def unrank(self, rank):
        assert 0 <= rank < self.count
        word = [0] * self.dimension
        state = self.root
        while state[0] < len(self.events):
            best, _ = self.minimum(*state)
            for action, child, local in self.transitions(*state):
                cost, count = self.minimum(*child)
                if count and cost + local == best:
                    if rank >= count:
                        rank -= count
                        continue
                    if action is not None:
                        word[action[0]] = action[1]
                    state = child
                    break
            else:
                raise ArithmeticError("missing conditional rank")
        assert rank == 0
        return tuple(word)


def prepare(signed, target, p, bound, exclude_zero):
    magnitude = bound * sum(abs(w) for w in signed)
    first = -((magnitude + target) // p)
    last = (magnitude - target) // p
    tables = [CarryTable(signed, target + k * p, bound, exclude_zero)
              for k in range(first, last + 1)]
    opt = min(tab.optimum for tab in tables if tab.count)
    words = [tab.unrank(index) for tab in tables if tab.optimum == opt
             for index in range(tab.count)]
    assert len(set(words)) == len(words)
    work = (len(tables), sum(tab.minimum.cache_info().currsize for tab in tables),
            sum(tab.digit_trials for tab in tables))
    return opt, set(words), work


def physical_check(n, p, cap, targets):
    best = {target: cap + 1 for target in targets}
    words = {target: set() for target in targets}
    visited = 0
    word = [0] * n

    def visit(i, energy, residue):
        nonlocal visited
        if i == n:
            visited += 1
            if residue in best and energy and energy <= best[residue]:
                if energy < best[residue]:
                    best[residue] = energy
                    words[residue].clear()
                words[residue].add(tuple(word))
            return
        for val in (-2, -1, 0, 1, 2):
            next_energy = energy + val * val
            if next_energy <= cap:
                word[i] = val
                visit(i + 1, next_energy, (residue + (val << i)) % p)

    visit(0, 0, 0)
    return best, words, visited


def main():
    n, p, omega, scramble = 16, 65537, 2, 317
    assert pow(omega, n, p) == p - 1
    # X - 2 is a native incumbent. X + 1 is an incumbent for target 3.
    cap = 5
    weights = [scramble * pow(omega, i, p) % p for i in range(n)]
    scalar, gauges = singleton_scan(weights, p)
    before = profile(weights, 1, p)[0]
    width, frontier, signed = profile(weights, scalar, p)
    print(f"native n={n} p={p} scalar={scalar} distinct singleton gauges={gauges} "
          f"gap width={before}->{width} original path frontier={frontier}")
    assert before > width and width == 0
    targets = (0, 3)
    from_dp = {}
    for t in targets:
        target = center(scalar * scramble * t, p)
        optimum, words, work = prepare(signed, target, p, 2, t == 0)
        assert all(sum(x * x for x in w) == optimum and
                   sum(x * pow(omega, i, p) for i, x in enumerate(w)) % p == t
                   for w in words)
        from_dp[t] = (optimum, words)
        print(f"original target={t} energy={optimum} physical ranks={len(words)} "
              f"carry lifts/states/digit trials={work}")
    best, confirmed, count = physical_check(n, p, cap, targets)
    assert all(from_dp[t] == (best[t], confirmed[t]) for t in targets)
    print(f"independent original words through energy {cap}, including zero: {count}")
    print(f"odd fraction tests against explicit search: {check_fractions()}")
    print("controlled non-singleton reconstruction "
          "(anchors/fraction tests/candidate gauges/scalar/centered output):",
          reconstruction_control())
    print("controlled endpoint error (fitted denominators; widths before and after "
          "each one-column omission):", omission_control())


if __name__ == "__main__":
    main()
