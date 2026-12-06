"""Count simultaneous mod-four linear checks on Boolean physical digits.

Integer rows, binary pins and a possible bound on the number of Fourier
variables are input. Polar dependencies can yield new binary affine pins.
"""

from itertools import combinations, product
from math import isqrt
from random import Random


def support(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def affine_space(n, eqs):
    """Return a particular bit vector and kernel basis, or None on contradiction."""
    pivots = {}
    for mask, rhs in eqs:
        while mask:
            i = mask.bit_length() - 1
            if i not in pivots:
                pivots[i] = mask, rhs
                break
            row, value = pivots[i]
            mask ^= row
            rhs ^= value
        if not mask and rhs:
            return None

    def complete(free, homogeneous):
        x = free
        for i, (mask, rhs) in sorted(pivots.items()):
            parity = (x & mask).bit_count() & 1
            if parity ^ (0 if homogeneous else rhs):
                x |= 1 << i
        return x

    base = complete(0, False)
    dirs = [complete(1 << i, True) for i in range(n) if i not in pivots]
    return base, dirs


def lift(base, dirs, coords):
    for i in support(coords):
        base ^= dirs[i]
    return base


def toggle(terms, item):
    if item in terms:
        terms.remove(item)
    else:
        terms.add(item)


def carry_form(row, target, base, dirs):
    def digit(x):
        residual = sum(row[i] for i in support(x)) - target
        assert residual % 2 == 0
        return (residual // 2) % 2

    zero = digit(base)
    first = [digit(base ^ d) for d in dirs]
    terms = {0} if zero else set()
    for i, v in enumerate(first):
        if v != zero:
            terms.add(1 << i)
    for i, j in combinations(range(len(dirs)), 2):
        if digit(base ^ dirs[i] ^ dirs[j]) ^ first[i] ^ first[j] ^ zero:
            terms.add((1 << i) | (1 << j))
    return terms


def polar_reduce(forms):
    """Row reduce the degree-two parts, keeping every affine remainder."""
    pivots = {}
    affine = []
    for original in forms:
        terms = original.copy()
        while terms:
            pivot = max((a for a in terms if a.bit_count() == 2), default=0)
            if not pivot:
                affine.append((sum(a for a in terms if a), int(0 in terms)))
                break
            if pivot not in pivots:
                pivots[pivot] = terms
                break
            terms ^= pivots[pivot]
    return list(pivots.values()), affine


def gauss_sum(terms, n):
    """Exact Σ(-1)^Q. Eliminate a coupled pair, using Σ_ab (-1)^(ab+aL+bM)=2(-1)^(LM)."""
    terms = terms.copy()
    pairs = 0
    while True:
        pair = next((a for a in terms if a.bit_count() == 2), None)
        if pair is None:
            if any(terms):
                return 0
            return (-1 if 0 in terms else 1) * (1 << (n - pairs))
        i = pair & -pair
        j = pair ^ i
        arow = [a ^ i for a in terms if a & i and not a & j]
        brow = [a ^ j for a in terms if a & j and not a & i]
        terms = {a for a in terms if not a & pair}
        for a, b in product(arow, brow):
            toggle(terms, a | b)
        pairs += 1


def count(n, checks, pins=(), polar_cap=None):
    """Return (count, affine-dimension/polar-rank trace); None count means cap hit."""
    if any(len(row) != n for row, _ in checks):
        raise ValueError("All rows must have the declared coordinate count")
    if any(mask < 0 or mask >> n or b not in (0, 1) for mask, b in pins):
        raise ValueError("Binary pin outside its coordinate range")
    binary = [(sum((a % 2) << i for i, a in enumerate(row)), target % 2) for row, target in checks]
    affine = affine_space(n, binary + list(pins))
    trace = []
    while affine is not None:
        base, dirs = affine
        dimension = len(dirs)
        forms = [carry_form(row, target, base, dirs) for row, target in checks]
        live, linear = polar_reduce(forms)
        trace.append((dimension, len(live)))
        if linear:
            subspace = affine_space(dimension, linear)
            if subspace is None:
                return 0, trace
            offset, frame = subspace
            assert len(frame) < dimension
            affine = lift(base, dirs, offset), [lift(0, dirs, d) for d in frame]
            continue
        if polar_cap is not None and len(live) > polar_cap:
            return None, trace
        total = 0
        for freq in range(1 << len(live)):
            q = set()
            for i in support(freq):
                q ^= live[i]
            total += gauss_sum(q, dimension)
        assert total >= 0 and total % (1 << len(live)) == 0
        return total >> len(live), trace
    return 0, trace


def graph_checks(H, x_sign, e_sign):
    # Physical x_i=x_sign[i]*b_i and e_i=e_sign[i]*b_(r+i).
    r = len(x_sign)
    return [
        ([a * s for a, s in zip(row, x_sign)] + [-e_sign[j] * int(j == i) for j in range(r)], 0)
        for i, row in enumerate(H)
    ]


def exact_prefixes(n, checks, pins):
    queries = {}
    found = set()

    def visit(prefix):
        forced = [(1 << j, b) for j, b in enumerate(prefix)]
        number, _ = count(n, checks, list(pins) + forced)
        queries[prefix] = number
        if not number:
            return
        if len(prefix) == n:
            found.add(prefix)
        else:
            visit(prefix + (0,))
            visit(prefix + (1,))

    visit(())
    return queries, found


def brute(n, checks, pins):
    return {
        bits
        for bits in product((0, 1), repeat=n)
        if all(sum(a * b for a, b in zip(row, bits)) % 4 == target % 4 for row, target in checks)
        and all(sum(bits[j] for j in support(mask)) % 2 == rhs for mask, rhs in pins)
    }


def minimum_audit(H, sites, cap):
    """Check unrestricted input x and all minimal lifts e, at a supplied total cap."""
    r = len(H)
    shell = [0] * (cap + 1)

    def visit(x, grade):
        if len(x) == r * sites:
            score = grade
            multiplicity = 1
            for j in range(sites):
                chunk = x[r * j : r * (j + 1)]
                for row in H:
                    digit = sum(a * b for a, b in zip(row, chunk)) % 4
                    score += min(digit, 4 - digit) ** 2
                    if digit == 2:
                        multiplicity *= 2
            if score <= cap:
                shell[score] += multiplicity
            # For finding a minimum, a more expensive congruent e can first
            # matter at x=0 and squared length 16.
            return
        bound = isqrt(cap - grade)
        for digit in range(-bound, bound + 1):
            visit(x + (digit,), grade + digit * digit)

    if cap >= 16:
        raise ValueError("This audit excludes alternative lifts of the zero word")
    visit((), 0)
    return next((g for g in range(1, cap + 1) if shell[g]), None), shell


def general_checks():
    rng = Random(91)
    for n in range(1, 8):
        for _ in range(8):
            rows = [
                ([rng.randrange(-4, 5) for _ in range(n)], rng.randrange(4))
                for _ in range(rng.randrange(1, 5))
            ]
            pins = [(rng.randrange(1 << n), rng.randrange(2)) for _ in range(rng.randrange(3))]
            actual, _ = count(n, rows, pins)
            assert actual == len(brute(n, rows, pins))
    checks = [([1] * 4 + [0] * 4, 0), ([0] * 4 + [1] * 4, 0)]
    assert count(8, checks) == (4, [(6, 2)])
    assert count(8, checks, polar_cap=1)[0] is None


def replay():
    general_checks()
    # Input family over Z[i]. The integer H acts independently at the 2 sites.
    r, degree = 4, 2
    signs = [(-1) ** i for i in range(r)]
    H = [[1 + int(i == j) for j in range(r)] for i in range(r)]
    checks = graph_checks(H, signs, signs)
    roots = []
    local = set()
    for parity in (0, 1):
        pins = [((1 << r) - 1, parity)]
        number, trace = count(2 * r, checks, pins)
        reads, words = exact_prefixes(2 * r, checks, pins)
        true = brute(2 * r, checks, pins)
        assert true == words and number == len(true)
        assert all(c == sum(word[: len(p)] == p for word in true) for p, c in reads.items())
        roots.append(number)
        local.update(words)
        print(
            "Input parity, affine/polar trace, records, prefix queries",
            parity,
            trace,
            number,
            len(reads),
        )
    assert roots == [6, 0]
    assert count(2 * r, checks, [((1 << r) - 1, 0)], 0)[0] is None
    # A complete, charged table of six local leaves now prices every exact energy.
    # Fresh sites have identical local tables and physically disjoint coordinates.
    shell = {0: 1}
    for _ in range(degree):
        updated = {}
        for g, mass in shell.items():
            for word in local:
                b = g + sum(word)
                updated[b] = updated.get(b, 0) + mass
        shell = updated
    assert shell == {0: 1, 4: 8, 8: 18, 12: 8, 16: 1}
    least = min(g for g in shell if g)
    bits = min(word for word in local if sum(word) == least)
    x = tuple(v * s for v, s in zip(bits[:r], signs))
    e = tuple(v * s for v, s in zip(bits[r:], signs))
    assert all((sum(a * b for a, b in zip(row, x)) - u) % 4 == 0 for row, u in zip(H, e))
    print("Two-site Boolean chart energy counts", dict(sorted(shell.items())))
    original_min, original_shell = minimum_audit(H, degree, least)
    assert original_min == least and original_shell[least] == 40
    print("One physical Gaussian graph minimum, all at the first site", x, e)
    print("Unrestricted original minima, including all sign patterns", original_shell[least])

    # Signed negacyclic multiplication by X+...+X^(n-1), a rank-one graph.
    n = 8
    h = [0] + [1] * (n - 1)
    matrix = [[h[(i - j) % n] * (1 if i >= j else -1) for j in range(n)] for i in range(n)]
    checks = graph_checks(matrix, [(-1) ** j for j in range(n)], [1] * n)
    even = [((1 << n) - 1, 0)]
    number, trace = count(2 * n, checks, even)
    assert number == 1 << (n // 2) and trace[-1][1] == 0
    least, _ = minimum_audit(matrix, 1, 4)
    assert least == 4
    x = [1, -1] + [0] * (n - 2)
    assert [sum(a * b for a, b in zip(row, x)) for row in matrix] == [1, 1] + [0] * (n - 2)
    print("Rank-one even branch, affine/polar trace and record count", trace, number)


if __name__ == "__main__":
    replay()
