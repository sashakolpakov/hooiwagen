"""Price all exponents of 2 + rho on a quartic orbit using two physical digits.

Run with python-flint: python3 experiments/two_digit_torus_pins.py

The degree-16 fixture was chosen for its two frequencies after a stride of eight.
The cap is the minimum row energy in the .99-LLL reduction of the native basis.
Only strictly more expensive seeds enter the charts. The full LLL basis already
attains the original minimum. The comparison here is the cost of pricing a chart.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from time import process_time

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_torus_arithmetic import ball, direct_ball, positive_chart_roots


def power_of_two_order(value, p):
    """The fixture has p - 1 a power of two. Repeated squaring takes O(log p)."""
    assert value and (p - 1) & (p - 2) == 0
    order = 1
    while value != 1:
        value = value * value % p
        order *= 2
    return order


def power_of_two_log(generator, value, order, p):
    """Read one exponent bit per round, using O(log²(order)) field operations."""
    exponent = 0
    for bit in range(order.bit_length() - 1):
        residual = value * pow(generator, -exponent, p) % p
        sign = pow(residual, order >> (bit + 1), p)
        assert sign in (1, p - 1)
        if sign != 1:
            exponent += 1 << bit
    assert pow(generator, exponent, p) == value
    return exponent


@dataclass
class Branch:
    seed: str
    residue: int
    forms: list
    inverses: dict


def make_branches(n, p, omega, seeds, cap):
    roots = positive_chart_roots(n, p, omega)
    m = len(roots)
    # A common factor in all evaluations is absorbed by their unknown scale.
    factors = [(2 + r) * pow(2 + roots[0], -1, p) % p for r in roots]
    period = max(power_of_two_order(b, p) for b in factors)
    stride = 1
    while len({pow(b, stride, p) for b in factors}) > 2:
        stride *= 2
    powers = [pow(b, stride, p) for b in factors]
    low, high = sorted(set(powers))
    generator = high * pow(low, -1, p) % p
    order = power_of_two_order(generator, p)
    assert stride * order == period

    branches = []
    for name, seed in seeds:
        values = [evaluate(seed, r, p) for r in roots]
        if energy(seed) <= cap or not all(values):
            continue
        for u in range(stride):
            # At t = u + stride*v, block j has residue X*C_j + Y*G_j
            # with X nonzero and Y/X = generator**v.
            forms = []
            for j in range(m):
                terms = [a * pow(b, u, p) * pow(r, -j, p) % p
                         for a, b, r in zip(values, factors, roots)]
                forms.append(tuple(
                    sum(a for a, c in zip(terms, powers) if c == frequency)
                    * pow(m, -1, p) % p for frequency in (low, high)
                ))
            inverses = {}
            for i, j in combinations(range(m), 2):
                a, b = forms[i]
                c, d = forms[j]
                det = (a*d - b*c) % p
                if det:
                    inverses[i, j] = pow(det, -1, p)
            assert inverses
            branches.append(Branch(name, u, forms, inverses))
    return branches, pow(roots[0], m, p), period, stride, generator, order


def physical_alphabet(nu, cap, p):
    blocks = {}
    for block, cost in ball(4, cap):
        value = evaluate(block, nu, p)
        assert value not in blocks
        blocks[value] = block, cost
    units = [pow(nu, j, p) for j in range(8)]
    assert len(set(units)) == 8
    # Simultaneous multiplication of both digits by a quartic root unit
    # preserves the energy of the full word and the original native check.
    pairs = [[] for _ in range(cap + 1)]
    seen = set()
    for word, cost in ball(8, cap):
        if not cost:
            continue
        a, b = evaluate(word[:4], nu, p), evaluate(word[4:], nu, p)
        if (a, b) not in seen:
            seen.update((a*unit % p, b*unit % p) for unit in units)
            for bound in range(cost, cap + 1):
                pairs[bound].append((a, b))
    return blocks, pairs


def cover_allocations(edges, zero_rows, allocations, pairs):
    """Cover every feasible cost allocation by an independent pair and cap."""
    pending = {e for e in allocations if all(e[i] == 0 for i in zero_rows)
               and all(e[i] + e[j] > 0 for i, j in edges)}
    # The second condition follows from the two independent equations and X != 0.
    plan = {}
    while pending:
        options = []
        for i, j in edges:
            previous = plan.get((i, j), 0)
            for bound in range(previous + 1, len(pairs)):
                covered = sum(e[i] + e[j] <= bound for e in pending)
                if covered:
                    extra = len(pairs[bound]) - len(pairs[previous])
                    options.append((Fraction(extra, covered), i, j, bound))
        _, i, j, bound = min(options)
        plan[i, j] = bound
        pending = {e for e in pending if e[i] + e[j] > bound}
    return plan


def decode(forms, x, y, blocks, cap, p):
    digits = [blocks.get((c*x + g*y) % p) for c, g in forms]
    if any(digit is None for digit in digits):
        return None
    if sum(cost for _, cost in digits) > cap:
        return None
    return tuple(v for column in zip(*(block for block, _ in digits)) for v in column)


def quartic_rotations(word):
    shift = len(word) // 4
    for _ in range(8):
        yield word
        word = tuple(-x for x in word[-shift:]) + word[:-shift]


def pin_search(branches, blocks, pairs, stride, generator, order, cap, p, omega):
    width = len(branches[0].forms)
    allocations = [e for e in product(range(cap + 1), repeat=width) if sum(e) <= cap]
    plans = {}
    found = defaultdict(set)
    exponents = defaultdict(set)
    per_seed = Counter()
    counts = Counter()
    for branch in branches:
        edges = tuple(branch.inverses)
        zero_rows = tuple(i for i, form in enumerate(branch.forms) if form == (0, 0))
        key = edges, zero_rows
        if key not in plans:
            plans[key] = cover_allocations(edges, zero_rows, allocations, pairs)
        seen = set()
        for (i, j), bound in plans[key].items():
            c, g = branch.forms[i]
            d, h = branch.forms[j]
            inverse = branch.inverses[i, j]
            for a, b in pairs[bound]:
                per_seed[branch.seed] += 1
                x = (a*h - b*g) * inverse % p
                y = (b*c - a*d) * inverse % p
                if not x or not y or (x, y) in seen:
                    continue
                seen.add((x, y))
                word = decode(branch.forms, x, y, blocks, cap, p)
                if word is None:
                    continue
                counts["physical reconstructions"] += 1
                if evaluate(word, omega, p):
                    continue
                ratio = y * pow(x, -1, p) % p
                counts["subgroup tests"] += 1
                if pow(ratio, order, p) == 1:
                    found[branch.seed].update(quartic_rotations(word))
                    exponents[branch.seed].add((branch.residue, ratio))
    for seed, solutions in exponents.items():
        exponents[seed] = {u + stride * power_of_two_log(generator, z, order, p)
                           for u, z in solutions}
    counts.update({"allocations": len(allocations), "pair plans": len(plans),
                   "pin pairs": sum(per_seed.values())})
    return found, exponents, per_seed, counts


def full_period_comparison(branches, blocks, pairs, generator, order, cap, p, omega):
    """Audit after acquisition. Sweep every exponent with one hashed ratio test."""
    def ratio_key(a, b):
        return a * pow(b, -1, p) % p if b else None

    by_ratio = defaultdict(list)
    for a, b in pairs[cap]:
        by_ratio[ratio_key(a, b)].append((a, b))
    found = defaultdict(set)
    matches = 0
    for branch in branches:
        i, j = next(iter(branch.inverses))
        c, g = branch.forms[i]
        d, h = branch.forms[j]
        z = 1
        for _ in range(order):
            a, b = (c + z*g) % p, (d + z*h) % p
            for left, right in by_ratio.get(ratio_key(a, b), ()):
                matches += 1
                scale = left * pow(a, -1, p) % p if a else right * pow(b, -1, p) % p
                word = decode(branch.forms, scale, scale*z % p, blocks, cap, p)
                if word is not None and not evaluate(word, omega, p):
                    found[branch.seed].update(quartic_rotations(word))
            z = z * generator % p
    return found, matches


def replay():
    n, p, omega = 16, 65537, 2
    start = process_time()
    lll = reduce_rows(native_basis(n, p, omega), 0.99)
    cap = min(map(energy, lll))
    seeds = [(f"LLL row {i}", row) for i, row in enumerate(lll)]
    for j in range(1, n):
        word = [0] * n
        word[0], word[j] = -pow(omega, j, p), 1
        seeds.append((f"X^{j} - {pow(omega, j, p)}", word))
    branches, nu, period, stride, generator, order = make_branches(n, p, omega, seeds, cap)
    blocks, pairs = physical_alphabet(nu, cap, p)
    found, exponents, trials, counts = pin_search(
        branches, blocks, pairs, stride, generator, order, cap, p, omega)
    pin_time = process_time() - start
    output = set().union(*found.values())
    hard_seed = "X^3 - 8"
    assert exponents[hard_seed] == {4094} and len(found[hard_seed]) == 8
    assert trials[hard_seed] == 2296 and counts["pin pairs"] == 33592
    assert not any(seed.startswith("LLL") for seed in found)

    start = process_time()
    swept, matches = full_period_comparison(branches, blocks, pairs, generator, order,
                                            cap, p, omega)
    sweep_time = process_time() - start
    reference = direct_ball(n, p, omega, cap)
    assert swept == found and output == reference
    assert len(reference) == 32 and {energy(f) for f in reference} == {cap} == {5}
    assert all(not evaluate(f, omega, p) for f in output)
    print(f"n={n} p={p} omega={omega}; native .99-LLL row cap={cap}, also the true minimum")
    print(f"Projective period {period}, stride {stride}, residual order {order}")
    print(f"{len(trials)} strict seeds, {len(branches)} branches, "
          f"{len(pairs[cap])} unit-class digit pairs through the cap")
    print("Pin search", dict(counts))
    print(f"{hard_seed}: {trials[hard_seed]} trials, exponent 4094, eight minima")
    print(f"PIN and full sweep agree by seed; {len(output)} independently verified minima "
          "(none from strict LLL seeds)")
    print(f"Full sweep: {len(branches)*order} exponents, {matches} digit-pair matches")
    print(f"CPU seconds: pins with setup {pin_time:.3f}, sweep reusing DFT rows {sweep_time:.3f}")


if __name__ == "__main__":
    replay()
