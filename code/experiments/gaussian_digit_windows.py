"""Recover native ternary words from four Gaussian digits of strict LLL anchors.

At each level choose zero or a Gaussian unit times one LLL row above the cap.
Four digits of 1+i determine a word modulo 4. The search visits sums of two
digit pairs; the original prime check is essential after coefficient centering.
Each digit satisfies f_t=u_t g_t+(1+i)f_(t+1) for the recovered word, since
(1+i)^4=-4 and 1+i is invertible at the native prime. All remainders are
checked integrally. Runtime after LLL is O(n times the sum of the four
reported counts for pair construction, suffix keys, prefix lookups, and
matching pairs), in fixed-size mask operations; a mask has n bits in general.
Memory holds the two pair tables, one suffix index, and the returned words.

The first fixture was selected retrospectively from a scan of small split
primes and roots. Both its cap and its strict row pool come from the input
LLL basis. The separate coefficient-ball join certifies the finite result.
"""

from collections import Counter, defaultdict
from itertools import product

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from skew_product_path_basis import direct_ball


def times_i(word):
    half = len(word) // 2
    return tuple(-a for a in word[half:]) + word[:half]


def plus(left, right):
    return tuple(a + b for a, b in zip(left, right))


def pack(word):
    """Bit masks for the two bits of each coefficient modulo four."""
    low = sum((a & 1) << j for j, a in enumerate(word))
    high = sum(((a >> 1) & 1) << j for j, a in enumerate(word))
    return low, high


def add_packed(left, right):
    a, b = left
    c, d = right
    return a ^ c, b ^ d ^ (a & c)


def ternary_word(low, high, n):
    return tuple(((low >> j) & 1) - 2 * ((high >> j) & 1) for j in range(n))


def anchor_layers(anchors):
    # Store an actual (original row number, power of i) for each residue.
    layers = [{(0, 0): None} for _ in range(4)]
    for index, anchor in anchors:
        digit = tuple(anchor)
        for layer in layers:
            rotated = digit
            for phase in range(4):
                layer.setdefault(pack(rotated), (index, phase))
                rotated = times_i(rotated)
            digit = plus(digit, times_i(digit))
    return layers


def digit_count(path):
    return sum(digit is not None for digit in path)


def pair_table(first, second, max_digits):
    table = {}
    for a, ia in first.items():
        for b, ib in second.items():
            key = add_packed(a, b)
            path = (ia, ib)
            cost = digit_count(path)
            if cost <= max_digits and (key not in table or cost < digit_count(table[key])):
                table[key] = path
    return table


def search(n, p, omega, cap, delta=.99, max_digits=4):
    if n < 2 or n & (n - 1) or pow(omega, n, p) != p - 1 or cap < 1:
        raise ValueError("expected a power-of-two degree, native root, and positive cap")
    if not 0 <= max_digits <= 4:
        raise ValueError("a four-layer window uses zero to four nonempty digits")
    rows = [tuple(r) for r in reduce_rows(native_basis(n, p, omega), delta)]
    anchors = [(i, r) for i, r in enumerate(rows) if energy(r) > cap]
    layers = anchor_layers(anchors)
    prefix = pair_table(*layers[:2], max_digits)
    suffix = pair_table(*layers[2:], max_digits)
    assert all(low == 0 for low, high in suffix)
    active = defaultdict(list)
    for (low, high), path in prefix.items():
        if 0 < low.bit_count() <= cap:
            active[low].append((high, path))

    stats = Counter()
    hits = {}
    for low, heads in active.items():
        # A ternary coefficient can have its high bit set only at an odd site.
        tails = defaultdict(list)
        for (_, high), path in suffix.items():
            tails[high & ~low].append((high, path))
        stats["suffix_key_builds"] += len(suffix)
        for first, head_path in heads:
            for second, tail_path in tails[first & ~low]:
                stats["matching_pairs"] += 1
                if digit_count(head_path) + digit_count(tail_path) > max_digits:
                    continue
                high = first ^ second
                word = ternary_word(low, high, n)
                stats["physical_tests"] += 1
                if evaluate(word, omega, p) == 0:
                    assert 0 < energy(word) <= cap
                    hits.setdefault(word, head_path + tail_path)
    stats.update(
        anchors=len(anchors),
        distinct_prefix=len(prefix),
        distinct_suffix=len(suffix),
        literal_paths=(1 + 4 * len(anchors)) ** 4,
        pair_constructions=len(layers[0]) * len(layers[1]) + len(layers[2]) * len(layers[3]),
        prefix_key_lookups=sum(map(len, active.values())),
    )
    return hits, rows, stats


def direct_two_row_words(rows, cap):
    zero = (0,) * len(rows[0])
    digits = {zero}
    for row in rows:
        if energy(row) <= cap:
            continue
        digit = row
        for _ in range(4):
            digits.add(digit)
            digit = times_i(digit)
    words = set()
    for a, b in product(digits, repeat=2):
        word = plus(a, b)
        if 0 < energy(word) <= cap:
            words.add(word)
    return words


def trace_path(word, path, rows, p, omega):
    remainder = word
    for digit in path:
        v = (0,) * len(word)
        if digit is not None:
            index, phase = digit
            v = rows[index]
            for _ in range(phase):
                v = times_i(v)
        diff = tuple(x - y for x, y in zip(remainder, v))
        # (1+i)^(-1)=(1-i)/2.
        numer = tuple(x - y for x, y in zip(diff, times_i(diff)))
        assert all(a % 2 == 0 for a in numer)
        remainder = tuple(a // 2 for a in numer)
        assert evaluate(remainder, omega, p) == 0
    return remainder


def root_orbits(words):
    out = set()
    for word in words:
        for _ in range(2 * len(word)):
            out.add(word)
            word = (-word[-1],) + word[:-1]
    return out


def replay():
    n, p, omega, delta = 16, 673, 107, .75
    raw_rows = reduce_rows(native_basis(n, p, omega), delta)
    cap = min(map(energy, raw_rows))
    hits, rows, stats = search(n, p, omega, cap, delta)
    carries = {f: trace_path(f, path, rows, p, omega) for f, path in hits.items()}
    for path in hits.values():
        for digit in path:
            if digit is not None:
                assert energy(rows[digit[0]]) > cap
    # Audit after selection. Count ordinary sums from the very same strict pool.
    reference = direct_ball(n, p, omega, cap)
    minimum = min(map(energy, reference))
    winners = {f for f in reference if energy(f) == minimum}
    two = direct_two_row_words(rows, cap)
    raw_winners = {r for r in rows if energy(r) == minimum}
    assert len(winners) == 64 and len(hits) == 4 and hits.keys() <= winners
    assert len(two) == 4 and hits.keys().isdisjoint(root_orbits(two))
    assert hits.keys() <= root_orbits(raw_winners)
    assert any(any(c) for c in carries.values())
    short_paths, _, short_stats = search(n, p, omega, cap, delta, max_digits=2)
    assert hits.keys() == short_paths.keys() and all(
        not any(trace_path(f, path, rows, p, omega)) for f, path in short_paths.items()
    )
    assert (cap, minimum, stats["anchors"]) == (4, 4, 7)
    print("PASS", (n, p, omega), "LLL energies", dict(sorted(Counter(map(energy, rows)).items())))
    print("four-digit search", dict(sorted(stats.items())))
    print("minima recovered", len(hits), "of", len(winners),
          "two-row minima", len(two), "in a different root orbit;",
          "unfiltered LLL also finds the minimum")
    print("two nonempty weighted digits also recover all four with zero terminal carry;",
          short_stats["physical_tests"], "physical tests")
    word = min(f for f in hits if any(carries[f]))
    print("witness", word, "digits (zero-based row, i-exponent)", hits[word],
          "nonzero terminal carry energy", energy(carries[word]))

    # Same test on a known LLL miss. Here no first Gaussian digit can hit a
    # true minimum class, even after allowing every root rotation of the rows.
    n, p, omega, delta = 16, 99713, 43978, .99
    baseline = reduce_rows(native_basis(n, p, omega), delta)
    cap = min(map(energy, baseline)) - 1
    missed, rows, stats = search(n, p, omega, cap, delta)
    reference = direct_ball(n, p, omega, cap)
    minimum = min(map(energy, reference))
    winners = {f for f in reference if energy(f) == minimum}

    def parity(word):
        return tuple((a + b) % 2 for a, b in zip(word, word[n // 2:]))

    possible = {parity(f) for f in root_orbits(rows)} | {(0,) * (n // 2)}
    assert not missed and cap == 9 and minimum == 8 and len(winners) == 32
    assert all(parity(f) not in possible for f in winners)
    print("PASS coverage check", (n, p, omega), "LLL minimum", cap + 1,
          "all", len(winners), "true minima at", minimum,
          "miss even the root-rotated first digit;", stats["physical_tests"], "physical tests")


if __name__ == "__main__":
    replay()
