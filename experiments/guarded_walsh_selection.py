"""Recover a positive parity bin by exact Walsh-prefix energy."""

from fractions import Fraction
from itertools import product
from math import isqrt

from congruence_dither_anchors import SplitBall, dot, energy
from guarded_carry_moments import shift, translation

START = (0, 0, 0)
ONE = (1, 0, 0)
ZERO = (0, 0, 0)


def digit_graph(raw, cap, modulus, target, height, coarse_target, alphabets=None):
    scale = max(map(abs, raw))
    coarse = [round(Fraction(height * a, scale)) for a in raw]
    states = {START}
    layers = []
    bound = isqrt(cap)
    if alphabets is None:
        alphabets = [range(-bound, bound + 1)] * len(raw)
    for score, small, digits in zip(raw, coarse, alphabets, strict=True):
        edges = {}
        following = set()
        for state in states:
            e, r, c = state
            moves = []
            for digit in digits:
                if e + digit * digit > cap:
                    continue
                quotient, residue = divmod(r + score * digit, modulus)
                head = (e + digit * digit, residue, c + small * digit)
                moves.append((head, digit, quotient))
                following.add(head)
            edges[state] = moves
        states = following
        layers.append(edges)
    sink = (cap, target % modulus, coarse_target)
    good = {sink}
    for i in reversed(range(len(layers))):
        live = {}
        for state, moves in layers[i].items():
            retained = [edge for edge in moves if edge[0] in good]
            if retained:
                live[state] = retained
        good = set(live)
        layers[i] = live
    return layers, sink


def add(left, right, sign=1):
    return tuple(a + sign * b for a, b in zip(left, right, strict=True))


def shift_pair(moments, first, second, degree):
    size = degree + 1
    left, right = translation(first, degree), translation(second, degree)
    intermediate = [
        [sum(v * moments[size * a + j] for a, v in enumerate(row)) for j in range(size)]
        for row in left
    ]
    return tuple(
        sum(v * intermediate[i][b] for b, v in enumerate(row))
        for i in range(size)
        for row in right
    )


def pair_moments(graph, sink, marked_sites, mask_prefix, suffix_xor, degree):
    marked_index = {site: index for index, site in enumerate(marked_sites)}
    size = (1 + degree) ** 2
    zero = (0,) * size
    states = {(START, START): (1,) + (0,) * (size - 1)}
    updates = 0
    for site, layer in enumerate(graph):
        index = marked_index.get(site)
        following = {}
        for (a, b), moments in states.items():
            for u, x, first in layer[a]:
                for v, y, second in layer[b]:
                    disagreement = (x < 0) != (y < 0)
                    if index is None:
                        sign = 1
                    elif index < len(mask_prefix):
                        sign = -1 if disagreement and mask_prefix[index] else 1
                    elif disagreement != bool(suffix_xor >> index & 1):
                        continue
                    else:
                        sign = 1
                    pair = (u, v)
                    following[pair] = add(
                        following.get(pair, zero),
                        shift_pair(moments, first, second, degree),
                        sign,
                    )
                    updates += 1
        states = following
    return states.get((sink, sink), zero), updates


def prefix_energy(graph, sink, polynomial, mask_prefix):
    final, updates = pair_moments(graph, sink, range(len(graph)), mask_prefix, 0, 2)
    mass = sum(
        a * b * final[3 * i + j]
        for i, a in enumerate(polynomial)
        for j, b in enumerate(polynomial)
    )
    assert mass >= 0
    return mass * 2 ** (len(graph) - len(mask_prefix)), updates


def suffix_parity(graph, sink, mask):
    suffix = [{sink: (ONE, ZERO)}]
    for layer, bit in reversed(list(zip(graph, mask, strict=True))):
        prev = {}
        for state, moves in layer.items():
            values = [ZERO, ZERO]
            for head, digit, quotient in moves:
                parity = int(bit and digit < 0)
                for remaining, moments in enumerate(suffix[-1][head]):
                    branch = parity ^ remaining
                    values[branch] = add(
                        values[branch], shift(moments, translation(quotient, 2))
                    )
            prev[state] = tuple(values)
        suffix.append(prev)
    suffix.reverse()
    return suffix


def find_mask(graph, sink, polynomial, threshold):
    trials = updates = 0
    root_energy = None

    def visit(prefix):
        nonlocal trials, updates, root_energy
        square_sum, work = prefix_energy(graph, sink, polynomial, prefix)
        trials += 1
        updates += work
        if not prefix:
            root_energy = square_sum
        if square_sum < threshold * threshold:
            return None
        if len(prefix) == len(graph):
            return prefix
        for bit in (0, 1):
            found = visit(prefix + (bit,))
            if found is not None:
                return found
        return None

    chosen = visit(())
    return chosen, root_energy, trials, updates


def lift_positive(graph, sink, polynomial, mask):
    suffix = suffix_parity(graph, sink, mask)
    values = [dot(polynomial, moment) for moment in suffix[0][START]]
    parity = max((0, 1), key=values.__getitem__)
    assert values[parity] > 0
    state, accumulated = START, 0
    masses = [values[parity]]
    word = []
    for i, layer in enumerate(graph):
        for head, digit, quotient in sorted(layer[state], key=lambda e: e[1]):
            rest = parity ^ int(mask[i] and digit < 0)
            total = accumulated + quotient
            moments = shift(suffix[i + 1][head][rest], translation(total, 2))
            value = dot(polynomial, moments)
            if value > 0:
                word.append(digit)
                masses.append(value)
                state, parity, accumulated = head, rest, total
                break
        else:
            raise AssertionError("positive prefix has no positive child")
    assert state == sink and parity == 0
    return tuple(word), values, masses


def audit_language(graph, sink):
    def visit(i, state, word, score):
        if i == len(graph):
            assert state == sink
            yield word, score
            return
        for head, digit, step in graph[i][state]:
            yield from visit(i + 1, head, word + (digit,), score + step)

    return list(visit(0, START, (), 0))


def replay(prime, omega, cap, modulus, height, coarse, expected):
    n = 8
    powers = [pow(omega, i, prime) for i in range(n)]
    raw = [(w + prime // 2) % prime - prime // 2 for w in powers]
    bound = isqrt(cap * energy(raw)) // prime
    carries = sorted(range(-bound, bound + 1), key=lambda k: (abs(k), k))
    total_trials = total_work = 0
    for chart_count, k in enumerate(carries, 1):
        target = prime * k
        graph, sink = digit_graph(raw, cap, modulus, target, height, coarse)
        if START not in graph[0]:
            continue
        quotient = target // modulus
        polynomial = (1 - quotient * quotient, 2 * quotient, -1)
        plain = suffix_parity(graph, sink, (0,) * n)
        root_mass = dot(polynomial, plain[0][START][0])
        if root_mass > 0:
            raise AssertionError("diagnostic scan has a positive unconditioned chart")
        threshold = 1 - root_mass
        mask, root_energy, trials, work = find_mask(graph, sink, polynomial, threshold)
        total_trials += trials
        total_work += work
        if mask is not None:
            break
    else:
        raise AssertionError("no carry has a positive parity")
    word, values, prefix = lift_positive(graph, sink, polynomial, mask)
    assert (
        dot(raw, word) == target
        and dot(powers, word) % prime == 0
        and energy(word) == cap
    )

    # Independent finite checks occur after the acquisition and witness descent.
    records = [(x, 1 - (v - quotient) ** 2) for x, v in audit_language(graph, sink)]
    spectrum = []
    for bits in product((0, 1), repeat=n):
        value = sum(
            weight * (-1) ** dot(bits, [z < 0 for z in x]) for x, weight in records
        )
        spectrum.append((bits, value))
    assert sum(value * value for _, value in spectrum) == root_energy
    masks = [bits for bits, value in spectrum if abs(value) >= threshold]
    assert mask in masks and min(map(sum, masks)) > 1
    for i in range(n):
        assert all(
            sum(weight for x, weight in records if x[i] == digit) <= 0
            for digit in {x[i] for x, _ in records}
        )
    audited = {x for x in SplitBall(prime, powers, cap).fiber(0, cap) if any(x)}
    assert word in audited and min(map(energy, audited)) == cap
    integer_mask = sum(bit << i for i, bit in enumerate(mask))
    assert (target, len(records), root_mass, integer_mask) == expected
    print(
        f"p={prime} B={cap} paths={len(records)} root={root_mass} mask={integer_mask} "
        f"parity_masses={values} Walsh_energy={root_energy} tests={trials} pair_updates={work}"
    )
    print(
        f"  positive_prefix={prefix} word={word} strong_masks={len(masks)} minimum_weight={min(map(sum, masks))}"
    )
    print(
        f"  carry={k} charts={chart_count} total_mask_tests={total_trials} "
        f"total_pair_updates={total_work}"
    )


if __name__ == "__main__":
    replay(113, 35, 5, 46, 0, 0, (0, 52, -88, 66))
    replay(881, 767, 7, 21, 1, -3, (-881, 14, -1199, 138))
