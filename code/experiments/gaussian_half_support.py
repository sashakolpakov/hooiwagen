"""Exact controls for a Gaussian orbit distinct-count difference.

The replay explicitly builds the half-label catalogue. It checks the
separate-projection identity and lazy readout, not an implicit count oracle.
"""

from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt


def energy(word):
    return sum(c * c for c in word)


def residue(word, weights, prime):
    return sum(c * w for c, w in zip(word, weights)) % prime


def rotate(word):
    return (-word[-1],) + word[:-1]


def rotations(word):
    result = []
    for _ in range(2 * len(word)):
        result.append(word)
        word = rotate(word)
    return set(result)


def integer_words(dimension, cap, height):
    if not dimension:
        yield ()
        return
    radius = min(height, isqrt(cap))
    for digit in range(-radius, radius + 1):
        yield from (
            (digit,) + suffix
            for suffix in integer_words(dimension - 1, cap - digit * digit, height)
        )


def sparse_unit_words(weights, cap, prime):
    for count in range(cap + 1):
        for sites in combinations(range(len(weights)), count):
            for signs in product((-1, 1), repeat=count):
                key = sum(weights[i] * sign for i, sign in zip(sites, signs)) % prime
                yield key, tuple(zip(sites, signs)), count


def gaussian_norm(a):
    return a[0] * a[0] + a[1] * a[1]


def gaussian_product(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def gaussian_gcd(a, b):
    while b != (0, 0):
        norm = gaussian_norm(b)
        numerator = gaussian_product(a, (b[0], -b[1]))
        quotient = tuple((2 * digit + norm) // (2 * norm) for digit in numerator)
        product_value = gaussian_product(b, quotient)
        a, b = b, (a[0] - product_value[0], a[1] - product_value[1])
    return a


def center(a, p):
    return (a + p // 2) % p - p // 2


def gaussian_tag(key, pi, prime):
    x, y = center(pi[0] * key, prime), center(-pi[1] * key, prime)
    assert x and y
    while x < 0 or y < 0:
        x, y = -y, x
    return x + prime * y


def read_positive_prefixes(scores2, scores4, domain):
    """Access only two prefix cardinalities during the readout."""
    queries = 0
    found = []

    def count(scores, lo, hi):
        return bisect_left(scores, hi) - bisect_left(scores, lo)

    def visit(lo, hi):
        nonlocal queries
        queries += 2
        difference = count(scores2, lo, hi) - count(scores4, lo, hi)
        if difference == 0:
            return
        assert difference > 0
        if hi - lo == 1:
            assert difference == 1
            found.append(lo)
            return
        middle = (lo + hi) // 2
        visit(lo, middle)
        visit(middle, hi)

    visit(0, domain)
    return found, queries


def read_arm_length(n, prime, root, cap, height):
    half = n // 2
    weights = [pow(root, j, prime) for j in range(n)]
    quarter = pow(root, half, prime)
    assert quarter * quarter % prime == prime - 1
    pi = gaussian_gcd((prime, 0), (-quarter, 1))
    assert gaussian_norm(pi) == prime and (pi[0] + pi[1] * quarter) % prime == 0
    half_cap = (cap + height * height) // 2
    if height == 1:
        records = sparse_unit_words(weights[:half], half_cap, prime)
    else:
        records = (
            (
                residue(word, weights, prime),
                tuple((i, c) for i, c in enumerate(word) if c),
                energy(word),
            )
            for word in integer_words(half, half_cap, height)
        )
    cheapest = {}
    pure = None
    scans = 0
    for key, word, cost in records:
        scans += 1
        if not key:
            if cost and (pure is None or cost < pure[0]):
                pure = cost, word
            continue
        old = cheapest.get(key)
        if old is None or cost < old[0]:
            cheapest[key] = (cost, word)

    # Two separate views of a single attained output catalogue.
    antipodes = []
    for key, (cost, _) in cheapest.items():
        if key > prime - key:
            continue
        x, y = center(pi[0] * key, prime), center(-pi[1] * key, prime)
        orientation = int(x * y < 0)
        antipodes.append((gaussian_tag(key, pi, prime), cost, orientation))
    full_tags = {tag for tag, _, _ in antipodes}
    keys = set()
    queries = 0
    arm_widths = []
    for a in range(max(0, cap - half_cap), min(half_cap, cap) + 1):
        b = min(half_cap, cap - a)
        first_projection = sorted(
            tag
            for tag, cost, orientation in antipodes
            if cost <= (b if orientation else a)
        )
        second_projection = sorted(set(first_projection))
        part, calls = read_positive_prefixes(
            first_projection, second_projection, prime * prime
        )
        assert len(part) == len(first_projection) - len(second_projection)
        arm_widths.append(len(part))
        keys.update(part)
        queries += calls

    def expand(entries, dimension):
        word = [0] * dimension
        for i, c in entries:
            word[i] = c
        return tuple(word)

    candidates = []
    if pure is not None and pure[0] <= cap:
        candidates.append(expand(pure[1], n))
    for tag in sorted(keys):
        candidate1 = (tag % prime) * pow(pi[0], -1, prime) % prime
        candidate2 = candidate1 * quarter % prime
        cost1, word1 = cheapest[candidate1]
        cost2, word2 = cheapest[candidate2]
        physical = expand(word1, half) + expand(word2, half)
        assert (
            residue(physical, weights, prime) == 0
            and energy(physical) == cost1 + cost2 <= cap
        )
        candidates.append(physical)
    print(
        f"arm n={n} p={prime} B={cap} H={height} h={half_cap} "
        f"local_records={scans} c2={len(antipodes)} c4={len(full_tags)} "
        f"ungraded_double={len(antipodes) - len(full_tags)} graded_double={len(keys)} "
        f"grade_windows={arm_widths} projected_counts={queries}"
    )
    return candidates


def audit_plain_halves(n, prime, root, cap):
    weights = [pow(root, j, prime) for j in range(n)]
    half = n // 2
    right = defaultdict(list)
    for word in integer_words(half, cap, isqrt(cap)):
        key = residue(word, weights[half:], prime)
        right[key].append(word)
    shell = []
    best = cap + 1
    for word in integer_words(half, cap, isqrt(cap)):
        key = -residue(word, weights[:half], prime) % prime
        for other in right.get(key, ()):
            score = energy(word) + energy(other)
            if score == 0 or score > min(best, cap):
                continue
            if score < best:
                shell = []
                best = score
            shell.append(word + other)
    return best, set(shell)


def audit_small_sparse(n, prime, root, cap):
    """Signed rotate one unit to +1, then split the unsettled support."""
    assert cap == 5
    weights = [pow(root, j, prime) for j in range(n)]
    tails = defaultdict(list)
    for key, word, cost in sparse_unit_words(weights[1:], 2, prime):
        tails[(cost, key)].append(tuple((i + 1, c) for i, c in word))
    best = cap + 1
    words = set()
    for score in range(1, cap + 1):
        lo = (score - 1) // 2
        hi = score - 1 - lo
        for (cost, key), bucket in tails.items():
            if cost != lo:
                continue
            other_bucket = tails.get((hi, (-1 - key) % prime), ())
            for left, right in product(bucket, other_bucket):
                if left and right and left[-1][0] >= right[0][0]:
                    continue
                physical = [0] * n
                for i, digit in ((0, 1),) + left + right:
                    physical[i] = digit
                words.update(rotations(tuple(physical)))
        if words:
            best = score
            break
    for i in range(1, n):
        assert (1 + 2 * weights[i]) % prime and (1 - 2 * weights[i]) % prime
    return best, words


def control(n, prime, root, cap, largest_height, audit):
    proposals = []
    for height in range(1, largest_height + 1):
        proposals.extend(read_arm_length(n, prime, root, cap, height))
    reference, expected = audit(n, prime, root, cap)
    attained = min(map(energy, proposals))
    assert attained == reference
    decoded = {
        item
        for word in proposals
        if energy(word) == attained
        for item in rotations(word)
    }
    assert decoded <= expected
    assert decoded == expected
    histogram = Counter(energy(word) for word in proposals)
    print(
        f"verified minimum={attained} decoded={len(decoded)} independent={len(expected)} "
        f"candidate_histogram={dict(sorted(histogram.items()))}"
    )


def stable_parity_control():
    n, prime, root, cap = 16, 47809, 21588, 8
    half = n // 2
    weights = [pow(root, j, prime) for j in range(n)]
    cheapest = {}
    scans = 0
    for word in integer_words(half, cap, isqrt(cap)):
        scans += 1
        key = residue(word, weights[::2], prime)
        cost = energy(word)
        if key == 0:
            assert cost == 0
            continue
        old = cheapest.get(key)
        if old is None or old[0] > cost:
            cheapest[key] = cost, word

    orbit_rows = {}
    for key, (cost, _) in cheapest.items():
        antipodal_key = pow(key, n, prime)
        old = orbit_rows.get(antipodal_key)
        if old is None or old[0] > cost:
            orbit_rows[antipodal_key] = cost, key
    folded = {pow(key, 2, prime) for key in orbit_rows}
    grade_counts = []
    live = set()
    queries = 0
    for a in range(cap + 1):
        first = sorted(
            pow(key, 2, prime)
            for key, (cost, _) in orbit_rows.items()
            if cost <= (a if key < prime - key else cap - a)
        )
        second = sorted(set(first))
        keys, calls = read_positive_prefixes(first, second, prime)
        queries += calls
        grade_counts.append(len(keys))
        live.update(keys)
    inv = pow(root, -1, prime)
    candidates = set()
    for folded_key in sorted(live):
        # A degree-2n field factorization also recovers these available roots.
        base = min(key for key in orbit_rows if pow(key, 2, prime) == folded_key)
        left_cost, left_label = orbit_rows[base]
        left = cheapest[left_label][1]
        right_cost, right = cheapest[-left_label * inv % prime]
        candidate = tuple(digit for pair in zip(left, right) for digit in pair)
        assert energy(candidate) == left_cost + right_cost <= cap
        assert residue(candidate, weights, prime) == 0
        candidates.update(rotations(candidate))
    _, audited = audit_plain_halves(n, prime, root, cap)
    assert candidates == audited
    print(
        f"stable parity n={n} p={prime} local_records={scans} H_cosets={len(orbit_rows)} "
        f"G_cosets={len(folded)} live={len(live)} calls={queries} "
        f"grade_windows={grade_counts} decoded={len(candidates)}"
    )


if __name__ == "__main__":
    control(16, 47809, 21588, 8, 2, audit_plain_halves)
    control(128, 6394600193, 2277866849, 5, 1, audit_small_sparse)
    stable_parity_control()
