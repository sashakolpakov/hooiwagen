"""Compare exact cyclic distance-transform and exhaustive residue updates for ideal CVP.

Run with python3 -B experiments/cyclic_syndrome_transform.py. The target generator
is shared with manuscript/dyadic-decoding/mixed_width.py. Timings are local.
"""

from array import array
from fractions import Fraction
from math import isqrt
from pathlib import Path
from random import Random
from runpy import run_path
from statistics import median
from time import perf_counter


def ideal_checks(n, p, degree):
    """Power-basis images of zeta_(2n) at one explicitly chosen prime."""
    if degree == 1:
        root = next(x for x in range(1, p) if pow(x, n, p) == p-1)
        return [(pow(root, j, p), 0) for j in range(n)]
    # In the nonsplit examples zeta^p = -1/zeta, so its norm is -1.
    for trace in range(p):
        if pow((trace*trace+4) % p, (p-1)//2, p) != p-1:
            continue
        x, y = 1, 0
        columns = []
        for _ in range(n):
            columns.append((x, y))
            x, y = y, (x + trace*y) % p
        if (x, y) == (p-1, 0):
            return columns
    raise ValueError("no quadratic factor with the required root order")


def orbits(column, p, size):
    """The additive cycles in F_p or F_p^2 along one syndrome column."""
    u, v = column
    seen = bytearray(size)
    for first in range(size):
        if seen[first]:
            continue
        a, b = first % p, first // p
        cycle = []
        for _ in range(p):
            code = a + p*b
            cycle.append(code)
            seen[code] = 1
            a, b = (a+u) % p, (b+v) % p
        yield cycle


def direct_update(old, counts, frac, den):
    """Try every finite predecessor on the cycle, counting tied lifts."""
    order = len(old)
    lifts = []
    for residue in range(order):
        lo = residue + order*((frac-den*residue)//(den*order))
        hi = lo+order
        e1, e2 = (den*lo-frac)**2, (den*hi-frac)**2
        lifts.append((min(e1, e2), lo if e1 <= e2 else hi, 1 + (e1 == e2)))
    best, ways, choice = [None]*order, [0]*order, [0]*order
    finite = [(j, c) for j, c in enumerate(old) if c is not None]
    for j in range(order):
        for u, previous in finite:
            extra, lift, multiplicity = lifts[(j-u) % order]
            cost = previous+extra
            if best[j] is None or cost < best[j]:
                best[j], ways[j], choice[j] = cost, counts[u]*multiplicity, lift
            elif cost == best[j]:
                ways[j] += counts[u]*multiplicity
    return best, ways, choice


def linear_update(old, counts, frac, den):
    """Use the lower envelope, including minimizers tied only at one query."""
    order = len(old)
    # A center c contributes den^2*j^2 - 2*den*(den*c+frac)*j + intercept.
    # Store exact rational crossings. Equal crossings survive as short-lived
    # optimal lines; dropping them would undercount ties.
    hull = []
    for shift in (-order, 0, order):
        for u, previous in enumerate(old):
            if previous is None:
                continue
            center = u+shift
            intercept = previous + (den*center+frac)**2
            num, divisor = 0, 1
            while hull:
                c0, i0, n0, d0 = hull[-1]
                num = intercept-i0
                divisor = 2*den*den*(center-c0)
                if len(hull) == 1 or num*d0 >= n0*divisor:
                    break
                hull.pop()
            hull.append((center, intercept, num, divisor))
    best, ways, choice = [None]*order, [0]*order, [0]*order
    if not hull:
        return best, ways, choice
    active = 0
    for j in range(order):
        while active+1 < len(hull) and hull[active+1][2] < j*hull[active+1][3]:
            active += 1
        center = hull[active][0]
        choice[j] = j-center
        best[j] = old[center % order] + (den*choice[j]-frac)**2
        ways[j] = counts[center % order]
        while active+1 < len(hull) and hull[active+1][2] == j*hull[active+1][3]:
            active += 1
            ways[j] += counts[hull[active][0] % order]
    return best, ways, choice


def syndrome(word, columns, p):
    a = sum(x*u for x, (u, _) in zip(word, columns)) % p
    b = sum(x*v for x, (_, v) in zip(word, columns)) % p
    return a+p*b


def decode(update, columns, p, degree, nums, den):
    size = p**degree
    shifts, fractions = zip(*(divmod(x, den) for x in nums))
    costs = [0] + [None]*(size-1)
    counts = [1] + [0]*(size-1)
    history = []
    direct_pairs = envelope_offers = envelope_queries = 0
    for col, fraction in zip(columns, fractions):
        next_costs = [None]*size
        next_counts = [0]*size
        parent = array('i', [0])*size
        for cycle in orbits(col, p, size):
            old = [costs[s] for s in cycle]
            finite = sum(c is not None for c in old)
            if not finite:
                continue
            direct_pairs += finite * len(cycle)
            envelope_offers += 3 * finite
            envelope_queries += len(cycle)
            weights, ways, lifts = update(old, [counts[s] for s in cycle], fraction, den)
            for j, s in enumerate(cycle):
                next_costs[s], next_counts[s], parent[s] = weights[j], ways[j], lifts[j]
        costs, counts = next_costs, next_counts
        history.append(parent)
    final = syndrome([-x for x in shifts], columns, p)
    state = final
    word = [0]*len(columns)
    for j in reversed(range(len(columns))):
        lift = history[j][state]
        word[j] = shifts[j]+lift
        u, v = columns[j]
        state = ((state % p - lift*u) % p) + p*((state // p-lift*v) % p)
    assert state == 0 and syndrome(word, columns, p) == 0
    assert costs[final] == sum((den*x-a)**2 for x, a in zip(word, nums))
    return costs[final], counts[final], word, (direct_pairs, envelope_offers, envelope_queries)


def independent_ball(columns, p, nums, den, cap):
    """Exhaust the small Euclidean ball in the original coefficient coordinates."""
    hits = []
    word = []
    def visit(left):
        if len(word) == len(nums):
            if syndrome(word, columns, p) == 0:
                hits.append(cap-left)
            return
        a = nums[len(word)]
        radius = isqrt(left)
        for x in range(-((radius-a)//den), (a+radius)//den+1):
            word.append(x)
            visit(left-(den*x-a)**2)
            word.pop()
    visit(cap)
    return min(hits), hits.count(min(hits))


def check_small():
    rng = Random(41)
    for order in range(1, 16):
        for den in (1, 2, 5):
            for frac in range(den):
                for _ in range(8):
                    old = [None if rng.randrange(3) == 0 else rng.randrange(30) for j in range(order)]
                    counts = [rng.randint(1, 4) for j in range(order)]
                    assert linear_update(old, counts, frac, den)[:2] == direct_update(
                        old, counts, frac, den)[:2]
    # Three parabolas meet at a query, including a line with no strict minimum.
    assert linear_update([0, 1, 0, None, None], [1]*5, 0, 1)[1][1] == 3
    for p, degree in ((17, 1), (3, 2)):
        columns = ideal_checks(4, p, degree)
        for nums in ([1,1,1,1], [3,1,2,-1], [7+2*10**30,0,1,-4]):
            result = decode(linear_update, columns, p, degree, nums, 2)
            assert independent_ball(columns, p, nums, 2, result[0]) == result[:2]


def benchmark(n, block_size, p, degree, sample_target):
    nums, den = sample_target(n)
    columns = ideal_checks(block_size, p, degree)
    blocks = n // block_size
    references = []
    elapsed = []
    for update in (linear_update, direct_update):
        durations = []
        for _ in range(3):
            start = perf_counter()
            results = [decode(update, columns, p, degree, nums[j::blocks], den) for j in range(blocks)]
            durations.append(perf_counter()-start)
        elapsed.append(median(durations))
        # Each variant returns its own verified witness, possibly different at ties.
        references.append([(r[0], r[1], r[3]) for r in results])
    assert references[0] == references[1]
    total = sum(r[0] for r in results)
    ties = 1
    for r in results:
        ties *= r[1]
    work = tuple(map(sum, zip(*(r[3] for r in results))))
    print(f"n={n} d={block_size} blocks={blocks} p={p} f0={degree} "
          f"states={p**degree} score={Fraction(total, den**2)} ties={ties} "
          f"pairs={work[0]} offers={work[1]} queries={work[2]} "
          f"envelope={elapsed[0]:.4f}s direct={elapsed[1]:.4f}s", flush=True)


if __name__ == "__main__":
    check_small()
    source = Path(__file__).resolve().parents[1] / "manuscript/dyadic-decoding/mixed_width.py"
    sample = run_path(str(source))["sample_target"]
    for params in ((16,16,97,1), (32,32,193,1), (32,32,31,2), (64,64,257,1), (1024,16,97,1)):
        benchmark(*params, sample)
