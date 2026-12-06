"""Acquire centered scales and search an energy ball by rational bit-tail rank.

The input is one check modulo an odd prime with all coordinates nonzero. The
scale menu covers a minimum of sufficient support if some scale has active
rank <= rank_cap. Pass small for a separate sparse search, or min_support
to acquire scales directly with no sparse search. A budget overflow is
inconclusive. Absence of a verified word does not exclude higher-rank layouts.

At a bit boundary a rank-t state has <=t independent input columns and its
aggregate has <=t determining entries in [-B,B]. Keeping all O(log p) entries
increases the storage per state but preserves the n^O(t) (2B+1)^O(t) bound.
For acquisition take u least with 2^u>(u+1)^t. A bin containing u starts
has colliding subset sums of their upper tails, since t pivot bit rows suffice.
The signed difference has nonzero original syndrome on a minimum support of
size >u (otherwise it is a shorter word). Only the d low bits in that bin
remain, yielding a multiplier proposal from <=u coordinates and |v|<u*2^d.
"""

import argparse
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd, isqrt


def centered(value, p):
    return (value + p // 2) % p - p // 2


def energy(x):
    return sum(a * a for a in x)


def dot(row, x):
    return sum(a * b for a, b in zip(row, x, strict=True))


@lru_cache(maxsize=8192)
def independent(masks):
    """Select input bit columns by fraction-free elimination over Q."""
    rows, basis = {}, []
    bits = max(masks, default=0).bit_length()
    for mask in masks:
        vector = [(mask >> j) & 1 for j in range(bits)]
        for j in sorted(rows):
            if vector[j]:
                v, w = vector[j], rows[j]
                vector = [w[j] * a - v * b for a, b in zip(vector, w)]
                divisor = gcd(*vector)
                if divisor > 1:
                    vector = [a // divisor for a in vector]
        pivot = next((j for j, v in enumerate(vector) if v), None)
        if pivot is not None:
            rows[pivot] = vector
            basis.append(mask)
    return tuple(basis)


def span(masks):
    return independent(tuple(sorted(set(masks) - {0})))


@dataclass(slots=True)
class Link:
    site: int
    digit: int
    parent: object


def word(link, n):
    x = [0] * n
    while link is not None:
        x[link.site] = link.digit
        link = link.parent
    return tuple(x)


@dataclass
class Stats:
    transitions: int = 0
    peak: int = 0
    calls: int = 0
    sparse_words: int = 0
    equivalent_scales: int = 0
    limit: int = 25_000_000

    def charge(self, count):
        self.transitions += count
        if self.transitions > self.limit:
            raise OverflowError("carry transition budget exhausted")


def fixed_scale(row, p, scale, cap, rank_cap, stats):
    """Least word through cap at this scale and active rank, or None."""
    stats.calls += 1
    heights = [centered(scale * h, p) for h in row]
    if any(h == 0 for h in heights):
        raise ValueError("the native row must have nonzero coordinates")
    bits = max(abs(h).bit_length() for h in heights)
    starts = [[] for _ in range(bits)]
    for i, h in enumerate(heights):
        start = (abs(h) & -abs(h)).bit_length() - 1
        starts[start].append(i)
    best = None
    # Negating a word covers the negative multiples with the same energy/rank.
    for multiple in range(cap * max(map(abs, heights)) // p + 1):
        stats.charge(1)
        target = multiple * p
        states = {(0, 0, (), (0,) * bits): None}
        for j, sites in enumerate(starts):
            # Keep the entire tail sum as an exact encoding. For a given basis
            # its entries at <=rank_cap pivot bits determine all other entries.
            next_states = {}
            stats.charge(len(states))
            for (e, carry, basis, tail), path in states.items():
                key = (e, carry + tail[0] - ((target >> j) & 1),
                       span(h >> 1 for h in basis), tail[1:])
                next_states.setdefault(key, path)
            states = next_states
            for i in sites:
                next_states = {}
                stats.charge(len(states))
                h = abs(heights[i]) >> (j + 1)
                sign = 1 if heights[i] > 0 else -1
                digits = tuple((h >> b) & 1 for b in range(bits - j - 1))
                for (e, carry, basis, tail), path in states.items():
                    next_states.setdefault((e, carry, basis, tail), path)
                    enlarged = span((*basis, h))
                    if len(enlarged) > rank_cap:
                        continue
                    bound = isqrt(cap - e)
                    stats.charge(2 * bound)
                    for value in range(-bound, bound + 1):
                        if value == 0:
                            continue
                        v = sign * value
                        new_tail = tuple(a + v * b for a, b in zip(tail, digits))
                        key = e + value * value, carry + v, enlarged, new_tail
                        if key not in next_states:
                            next_states[key] = Link(i, value, path)
                states = next_states
                stats.peak = max(stats.peak, len(states))
            states = {(e, c // 2, b, tail): path for (e, c, b, tail), path in states.items()
                      if c % 2 == 0}
            stats.charge(len(next_states))
            if not states:
                break
        stats.charge(len(states))
        for (e, carry, _, _), path in states.items():
            if e and carry == target >> bits and (best is None or e < energy(best)):
                best = word(path, len(row))
                if energy(best) != e or dot(heights, best) != target or dot(row, best) % p:
                    raise ArithmeticError("carry witness failed original verification")
    return best


def collision_size(t):
    u = 1
    while 2**u <= (u + 1)**t:
        u += 1
    return u


def acquire(row, p, t, min_support, menu_cap):
    """All multipliers certified by the clustered-start collision, up to sign."""
    u = collision_size(t)
    if min_support <= u:
        raise ValueError(f"support lower bound must exceed collision size {u}")
    bits = (p // 2).bit_length()
    bins = min(bits, min_support // u)
    intervals = [(j * bits // bins, (j + 1) * bits // bins) for j in range(bins)]
    # When v spans all nonzero residues modulo sign, one run through half the
    # modulus is the cheaper equivalent enumeration. Its numerical cost is paid.
    full = any(u * (2**(end - a) - 1) >= p // 2 for a, end in intervals)
    if full:
        if p // 2 > menu_cap:
            raise OverflowError("full multiplier menu exceeds budget")
        return range(1, p // 2 + 1), p // 2, True
    numerators = sum(comb(len(row), j) * 2**(j - 1) for j in range(1, min(u, len(row)) + 1))
    cost = numerators * sum(u * (2**(end - a) - 1) for a, end in intervals)
    if cost > menu_cap:
        raise OverflowError("clustered multiplier enumeration exceeds budget")
    menu = {1}
    for size in range(1, min(u, len(row)) + 1):
        for sites in combinations(range(len(row)), size):
            for signs in product((-1, 1), repeat=size - 1):
                residue = (row[sites[0]] + sum(v * row[i] for v, i in zip(signs, sites[1:]))) % p
                if residue:
                    inverse = pow(residue, -1, p)
                    for a, end in intervals:
                        multiplier = (1 << a) * inverse
                        for v in range(1, u * (2**(end - a) - 1) + 1):
                            menu.add(abs(centered(multiplier * v, p)))
    return sorted(menu), cost, False


def ball(n, cap, support):
    """Independent sparse enumeration, including every sign of each digit."""
    x = [0] * n

    def fill(sites, j, budget):
        if j == len(sites):
            yield tuple(x)
            return
        # Reserve at least one unit of energy for each remaining site.
        maximum = isqrt(budget - (len(sites) - j - 1))
        for magnitude in range(1, maximum + 1):
            for value in (-magnitude, magnitude):
                x[sites[j]] = value
                yield from fill(sites, j + 1, budget - value * value)
        x[sites[j]] = 0

    for size in range(min(n, cap, support) + 1):
        for sites in combinations(range(n), size):
            yield from fill(sites, 0, cap)


def scale_symmetries(row, p):
    """Multipliers preserving this coordinate check up to signs and permutation."""
    heights = sorted(abs(centered(h, p)) for h in row)
    inverse = pow(heights[0], -1, p)
    candidates = {abs(centered(h * inverse, p)) for h in heights}
    return [g for g in candidates if sorted(abs(centered(g * h, p)) for h in heights) == heights]


def search(row, p, cap, t, small=None, menu_cap=100_000, sparse_cap=100_000,
           transition_cap=25_000_000, *, min_support=None):
    """Return the least verified word found, or None, with scale and paid counts.

    small checks every support through the cutoff, then acquires scales above
    it. min_support skips sparse enumeration altogether. In either mode the
    carry DP accepts every nonzero physical word it finds, whatever its support.
    """
    if p <= 2 or p % 2 == 0 or not row or any(h % p == 0 for h in row) or min(cap, t) < 0:
        raise ValueError("expected a nonempty nonzero-coordinate odd-prime check and nonnegative caps")
    if (small is None) == (min_support is None):
        raise ValueError("choose either small or min_support")
    if min(menu_cap, sparse_cap, transition_cap) < 0 or (small is not None and small < 0):
        raise ValueError("budgets and sparse cutoff must be nonnegative")
    if min_support is not None and not collision_size(t) < min_support <= len(row):
        raise ValueError("min_support must exceed the collision size and be at most the dimension")
    stats = Stats(limit=transition_cap)
    best = winning_scale = None
    if cap <= 1:
        return best, winning_scale, stats, (0, 0, False)
    if small is not None:
        for x in ball(len(row), cap, small):
            if stats.sparse_words >= sparse_cap:
                raise OverflowError("sparse support budget exhausted")
            stats.sparse_words += 1
            if any(x) and dot(row, x) % p == 0 and (best is None or energy(x) < energy(best)):
                best = x
        min_support = small + 1
    # No unit vector can satisfy this nonzero-coordinate check.
    exhausted_energy = max(1, small) if small is not None else 1
    budget = cap if best is None else energy(best) - 1
    if budget <= exhausted_energy or (small is not None and small >= len(row)):
        return best, winning_scale, stats, (0, 0, False)
    menu, cost, full = acquire(row, p, t, min_support, menu_cap)
    symmetries = scale_symmetries(row, p)
    seen = set()
    for scale in menu:
        budget = cap if best is None else energy(best) - 1
        if budget <= exhausted_energy:
            break
        if scale in seen:
            stats.equivalent_scales += 1
            continue
        if len(symmetries) > 1:
            seen.update(abs(centered(scale * g, p)) for g in symmetries)
        x = fixed_scale(row, p, scale, budget, t, stats)
        if x is not None:
            best, winning_scale = x, scale
    return best, winning_scale, stats, (p // 2 if full else len(menu), cost, full)


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * v * determinant([r[:j] + r[j + 1:] for r in matrix[1:]])
               for j, v in enumerate(matrix[0]))


def allowed_support(heights, x, t):
    # Independent reference. A positive Gram determinant detects t+1
    # independent real bit vectors.
    for e in range(1, max(heights).bit_length() + 1):
        tails = [h >> e for h, value in zip(heights, x) if value and h % (1 << e)]
        for cols in combinations(tails, t + 1):
            if determinant([[(a & b).bit_count() for b in cols] for a in cols]):
                return False
    return True


def brute(row, p, cap):
    digits = range(-isqrt(cap), isqrt(cap) + 1)
    return [x for x in product(digits, repeat=len(row))
            if 0 < energy(x) <= cap and dot(row, x) % p == 0]


def replay():
    assert len(span((3, 5, 6))) == 3  # Binary rank two, rational rank three.
    small_row = tuple(pow(10, i, 73) for i in range(4))
    reference = brute(small_row, 73, 9)
    comparisons = 0
    for scale in (1, 2, 3, 7, 13):
        heights = [abs(centered(scale * h, 73)) for h in small_row]
        for t in range(3):
            for cap in (8, 9):
                got = fixed_scale(small_row, 73, scale, cap, t, Stats())
                expected = min((energy(x) for x in reference if energy(x) <= cap
                                and allowed_support(heights, x, t)), default=None)
                assert (None if got is None else energy(got)) == expected
                comparisons += 1
    for name, p, row, cap in (
        ("native n=8", 641, tuple(pow(16, i, 641) for i in range(8)), 7),
        ("four-coordinate check", 65537, (22599, 33899, 36176, 27137), 4),
    ):
        # Only the row, ordinary budget, and rank/support parameters enter
        # selection. Compute the unrestricted reference after the answer.
        got, scale, stats, (candidates, proposals, full) = search(row, p, cap, 1, 3)
        assert got is not None and scale is not None and scale != 1
        reference = brute(row, p, cap)
        assert got in reference and energy(got) == min(map(energy, reference))
        assert fixed_scale(row, p, 1, cap, 1, Stats()) is None
        assert not full
        print(f"{name}: scale={scale}, energy={energy(got)}, word={got}, "
              f"{stats.calls}/{candidates} scales tried, {proposals} proposal bound, "
              f"{stats.transitions} charged steps, peak {stats.peak} states")
    row = tuple(pow(16, i, 641) for i in range(8))
    for lower in (4, 7):
        got, scale, stats, (candidates, _, _) = search(row, 641, 7, 1, min_support=lower,
                                                      sparse_cap=0)
        assert got is not None and energy(got) == 7 and sum(map(bool, got)) == 4
        assert stats.sparse_words == 0 and stats.calls + stats.equivalent_scales == candidates
        # The second lower bound deliberately exceeds the witness support.
        print(f"dense only: lower={lower}, scale={scale}, energy={energy(got)}, "
              f"{stats.sparse_words} sparse words, {stats.calls} scale calls, "
              f"{stats.equivalent_scales} equivalent skips")
    try:
        acquire(small_row, 73, 1, 3, 1)
    except OverflowError:
        pass
    else:
        raise AssertionError("acquisition cap did not report overflow")
    for budgets in (dict(small=3, sparse_cap=0), dict(min_support=4, transition_cap=0)):
        try:
            search(small_row, 73, 9, 1, **budgets)
        except OverflowError:
            pass
        else:
            raise AssertionError(f"unfunded search unexpectedly completed: {budgets}")
    print(f"PASS {comparisons} exhaustive fixed-scale comparisons, four blind searches, three cap overflows")


def main():
    parser = argparse.ArgumentParser(description="Search a native prime check or run the finite replay.")
    parser.add_argument("--native", type=int, nargs=3, metavar=("N", "P", "ROOT"))
    parser.add_argument("--energy", type=int)
    parser.add_argument("--rank", type=int, default=1)
    parser.add_argument("--min-support", type=int, help="dense-only acquisition, with no sparse search")
    parser.add_argument("--menu-cap", type=int, default=100_000)
    parser.add_argument("--transition-cap", type=int, default=25_000_000)
    args = parser.parse_args()
    if args.native is None:
        if args.energy is not None or args.min_support is not None:
            parser.error("--energy and --min-support require --native")
        replay()
        return
    if args.energy is None or args.min_support is None:
        parser.error("native dense-only search requires --energy and --min-support")
    n, p, root = args.native
    if n <= 0 or n & (n - 1) or p <= 2 or pow(root, n, p) != p - 1:
        parser.error("expected a power-of-two degree and root^n = -1 modulo the supplied odd prime")
    row = tuple(pow(root, i, p) for i in range(n))
    try:
        got, scale, stats, (candidates, _, _) = search(
            row, p, args.energy, args.rank, min_support=args.min_support, sparse_cap=0,
            menu_cap=args.menu_cap, transition_cap=args.transition_cap)
    except OverflowError as exc:
        parser.exit(2, f"Inconclusive: {exc}\n")
    except ValueError as exc:
        parser.error(str(exc))
    result = f"energy={energy(got)}, scale={scale}, word={got}" if got is not None else "no verified word"
    print(f"{result}; {stats.calls}/{candidates} scales, {stats.equivalent_scales} equivalent skips, "
          f"{stats.sparse_words} sparse words, {stats.transitions} charged steps, peak {stats.peak} states")


if __name__ == "__main__":
    main()
