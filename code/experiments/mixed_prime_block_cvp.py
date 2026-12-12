"""Two independent exact decoders for the product of a degree-8 check and a split check.

Run with python3 -B experiments/mixed_prime_block_cvp.py. The fixed target matches
manuscript/dyadic-decoding/mixed_width.py. Both decoders return a closest point,
its exact squared distance and the number of ties.
"""

from array import array
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path
from statistics import median
from time import perf_counter

from cyclic_syndrome_transform import linear_update


N, SMALL, LARGE = 64, 17, 257
BLOCK_SIZE = BLOCKS = 8
GROUP = SMALL*LARGE
LOCAL_ROOT = next(x for x in range(1, SMALL) if pow(x, BLOCK_SIZE, SMALL) == SMALL-1)
GLOBAL_ROOT = next(x for x in range(1, LARGE) if pow(x, N, LARGE) == LARGE-1)


def column(i):
    """CRT representative of (local, global) coefficient contributions."""
    local = pow(LOCAL_ROOT, i//BLOCKS, SMALL)
    glob = pow(GLOBAL_ROOT, i, LARGE)
    return glob + LARGE*((local-glob)*pow(LARGE, -1, SMALL) % SMALL)


def belongs(word):
    if sum(x*pow(GLOBAL_ROOT, i, LARGE) for i, x in enumerate(word)) % LARGE:
        return False
    return all(sum(word[b+BLOCKS*k]*pow(LOCAL_ROOT, k, SMALL) for k in range(BLOCK_SIZE)) % SMALL == 0
               for b in range(BLOCKS))


def envelope_decode(nums, den, order):
    costs = [0] + [None]*(GROUP-1)
    counts = [1] + [0]*(GROUP-1)
    parents = []
    peak, offers, queries = 0, 0, 0
    for j, i in enumerate(order):
        g = column(i)
        cycle = [(g*t) % GROUP for t in range(GROUP)]
        shift, frac = divmod(nums[i], den)
        old = [costs[s] for s in cycle]
        offers += 3*sum(v is not None for v in old)
        queries += GROUP
        weights, ways, lifts = linear_update(old, [counts[s] for s in cycle], frac, den)
        parent = array('i', [0])*GROUP
        costs, counts = [None]*GROUP, [0]*GROUP
        closing = j % BLOCK_SIZE == BLOCK_SIZE-1
        for t in range(GROUP):
            s = cycle[(t+shift) % GROUP]
            if not closing or s % SMALL == 0:
                costs[s], counts[s], parent[s] = weights[t], ways[t], lifts[t]+shift
        peak = max(peak, sum(v is not None for v in costs))
        parents.append(parent)
    word, state = [0]*N, 0
    for j in reversed(range(N)):
        i = order[j]
        word[i] = parents[j][state]
        state = (state-column(i)*word[i]) % GROUP
    assert state == 0 and belongs(word)
    assert sum((den*x-a)**2 for x, a in zip(word, nums)) == costs[0]
    return (costs[0], counts[0], word), (peak, offers, queries)


def local_minimum(nums, den):
    """Independent direct 17-state minimum; no global check or envelope."""
    costs = {0: 0}
    for k, a in enumerate(nums):
        coefficient = pow(LOCAL_ROOT,k,SMALL)
        following = {}
        for residue in range(SMALL):
            lower = residue + SMALL*((a-den*residue)//(den*SMALL))
            extra = min((den*lower-a)**2, (den*(lower+SMALL)-a)**2)
            for old, cost in costs.items():
                key = (old + residue*coefficient) % SMALL
                total = cost+extra
                if key not in following or total < following[key]:
                    following[key] = total
        costs = following
    return costs[0]


def local_ball(nums, den, b, cap):
    """All local 8-dimensional words through cap, imposing only the 17-check."""
    points, prefix = [], []
    nodes = 0
    suffix_bounds = [0]*(BLOCK_SIZE+1)
    for k in reversed(range(BLOCK_SIZE)):
        rem = nums[k] % den
        suffix_bounds[k] = suffix_bounds[k+1]+min(rem,den-rem)**2

    def visit(k, spent, check, glob):
        nonlocal nodes
        nodes += 1
        if k == BLOCK_SIZE:
            if check == 0:
                points.append((spent, glob, tuple(prefix)))
            return
        remaining = cap-spent-suffix_bounds[k+1]
        if remaining < 0:
            return
        a = nums[k]
        r = isqrt(remaining)
        for x in range(-((r-a)//den), (r+a)//den+1):
            prefix.append(x)
            visit(k+1, spent+(den*x-a)**2, (check+x*pow(LOCAL_ROOT,k,SMALL)) % SMALL,
                  (glob+x*pow(GLOBAL_ROOT,b+BLOCKS*k,LARGE)) % LARGE)
            prefix.pop()
    visit(0,0,0,0)
    return points, nodes


def ball_join(nums, den):
    """Start at the exact product lower bound and increase the excess radius."""
    blocks = [nums[b::BLOCKS] for b in range(BLOCKS)]
    minima = [local_minimum(block, den) for block in blocks]
    lower = sum(minima)
    excess = trials = nodes = combinations = 0
    while True:
        trials += 1
        states = {0:(0,1,())}
        sizes = []
        for b, block in enumerate(blocks):
            words, tested = local_ball(block, den, b, minima[b]+excess)
            sizes.append(len(words))
            nodes += tested
            following = {}
            for cost, glob, local in words:
                extra = cost-minima[b]
                for s, (prev, count, chunks) in states.items():
                    combinations += 1
                    total = prev+extra
                    if total > excess:
                        continue
                    key = (s+glob) % LARGE
                    old = following.get(key)
                    if old is None or total < old[0]:
                        following[key] = (total, count, chunks+(local,))
                    elif total == old[0]:
                        following[key] = (total, count+old[1], old[2])
            states = following
        if 0 in states:
            delta, ways, chunks = states[0]
            word = [chunks[i % BLOCKS][i//BLOCKS] for i in range(N)]
            assert belongs(word) and sum((den*x-a)**2 for x,a in zip(word,nums)) == lower+delta
            return (lower+delta,ways,word), (trials,lower,excess,sizes,nodes,combinations)
        excess = max(1,den**2//8) if excess == 0 else 2*excess


def timed(method, *args):
    samples = []
    for _ in range(3):
        start = perf_counter()
        result = method(*args)
        samples.append(perf_counter()-start)
    return result, median(samples)


if __name__ == "__main__":
    source = Path(__file__).resolve().parents[1] / "manuscript/dyadic-decoding/mixed_width.py"
    common = run_path(str(source))
    nums, den = common["sample_target"](N)
    (env, (peak, offers, queries)), te = timed(envelope_decode, nums, den, common["traversal"](N))
    (ind, (trials,lo,budget,sizes,nodes,joins)), ti = timed(ball_join, nums, den)
    assert env[:2] == ind[:2]
    if env[1] == 1:
        assert env[2] == ind[2]
    print(f"n={N} local_degree=8 local_prime={SMALL} local_root={LOCAL_ROOT} "
          f"global_prime={LARGE} global_root={GLOBAL_ROOT} states={peak} "
          f"exact_distance_squared={Fraction(env[0],den**2)} ties={env[1]}")
    print(f"cyclic envelope offers={offers} queries={queries} wall_seconds={te:.4f}")
    print(f"independent block enumeration lower_bound={Fraction(lo,den**2)} "
          f"final_excess_budget={Fraction(budget,den**2)} rounds={trials} "
          f"final_local_ball_sizes={sizes} nodes={nodes} joins={joins} wall_seconds={ti:.4f}")
