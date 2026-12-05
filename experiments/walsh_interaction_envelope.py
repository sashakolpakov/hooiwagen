"""Acquire and optimize a low-width Walsh interaction envelope exactly."""

from fractions import Fraction
from itertools import combinations

from congruence_dither_anchors import SplitBall, dot, energy
from guarded_carry_moments import shift, translation
from guarded_walsh_selection import START, add, digit_graph, pair_moments


def submasks(scope):
    current = scope
    while True:
        yield current
        if not current:
            return
        current = (current - 1) & scope


class Tape:
    def __init__(self, layers, sink, sites, polynomial):
        self.layers, self.sink, self.polynomial = layers, sink, polynomial
        self.sites = tuple(sites)
        self.dimension = len(self.sites)
        self.site_masks = {site: 1 << j for j, site in enumerate(self.sites)}
        self.pair_updates = 0
        self.single_updates = 0

    def coefficient(self, mask=0, tag=None, prefix=()):
        states = {START: (1, 0, 0)}
        for i, layer in enumerate(self.layers):
            site_mask = self.site_masks.get(i, 0)
            following = {}
            for state, moments in states.items():
                for head, digit, value in layer[state]:
                    marked = site_mask if digit < 0 else 0
                    if i < len(prefix) and digit != prefix[i]:
                        continue
                    if site_mask and tag is not None and marked != tag & site_mask:
                        continue
                    direction = -1 if marked & mask else 1
                    following[head] = add(
                        following.get(head, (0, 0, 0)),
                        shift(moments, translation(value, 2)),
                        direction,
                    )
                    self.single_updates += 1
            states = following
        return dot(self.polynomial, states.get(self.sink, (0, 0, 0)))

    def correlation(self, displacement):
        final, updates = pair_moments(
            self.layers, self.sink, self.sites, (), displacement, 2
        )
        self.pair_updates += updates
        return sum(
            a * b * final[3 * i + j]
            for i, a in enumerate(self.polynomial)
            for j, b in enumerate(self.polynomial)
        )

    def interaction_edges(self):
        zero = self.correlation(0)
        one = [self.correlation(1 << i) for i in range(self.dimension)]
        edges = set()
        for i, j in combinations(range(self.dimension), 2):
            energy = zero - one[i] - one[j] + self.correlation((1 << i) | (1 << j))
            assert energy >= 0
            if energy:
                edges.add((i, j))
        return edges, zero


def eliminate(dimension, edges):
    neighbors = {i: set() for i in range(dimension)}
    for i, j in edges:
        neighbors[i].add(j)
        neighbors[j].add(i)
    result = []
    while neighbors:
        i = min(neighbors, key=lambda j: (len(neighbors[j]), j))
        adjacent = neighbors.pop(i)
        result.append((1 << i, (1 << i) + sum(1 << j for j in adjacent)))
        for j in adjacent:
            neighbors[j].remove(i)
            neighbors[j].update(adjacent - {j})
    return result


def optimize(tape, edges, correlation_zero, width_cap=8):
    order = eliminate(tape.dimension, edges)
    width = max(bag.bit_count() - 1 for _, bag in order)
    if width > width_cap:
        raise ValueError("the measured elimination width exceeds the paid cap")
    masks = {u for _, bag in order for u in submasks(bag)}
    coefficients = {mask: tape.coefficient(mask) for mask in masks}
    factors = [
        (mask, {x: (-1) ** x.bit_count() * value for x in submasks(mask)})
        for mask, value in coefficients.items()
        if value
    ]
    history = []
    for bit, bag in order:
        incident = [(scope, table) for scope, table in factors if scope & bit]
        factors = [(scope, table) for scope, table in factors if not scope & bit]
        scope = 0
        for support, _ in incident:
            scope |= support
        scope &= ~bit
        assert scope & ~bag == 0
        maximum, choice = {}, {}
        for x in submasks(scope):
            low = sum(table[x & support] for support, table in incident)
            high = sum(table[(x | bit) & support] for support, table in incident)
            maximum[x] = max(low, high)
            choice[x] = bit if high > low else 0
        factors.append((scope, maximum))
        history.append((scope, choice))
    tag = 0
    for scope, choice in reversed(history):
        tag |= choice[tag & scope]
    scale = 1 << tape.dimension
    maximum = Fraction(sum(table[0] for _, table in factors), scale)
    leakage = correlation_zero - Fraction(
        sum(w * w for w in coefficients.values()), scale
    )
    assert leakage >= 0
    return tag, maximum, leakage, width, coefficients


def cube(dimension, scale, extra_pair=False):
    plain = {START: ((START, 0, -2 * scale), (START, -1, 0))}
    layers = [plain] * dimension
    if extra_pair:
        memory = ((0, 0, 1), (0, 0, 2))
        layers[0] = {START: ((memory[0], 0, -2 * scale), (memory[1], -1, 0))}
        layers[1] = {
            state: ((START, 0, -2 * scale + (-1) ** i), (START, -1, -((-1) ** i)))
            for i, state in enumerate(memory)
        }
    return Tape(layers, START, range(dimension), (scale, 1, 0))


def sparse_cube_replay():
    dimension = 40
    tape = cube(dimension, 1)
    edges, zero = tape.interaction_edges()
    tag, maximum, leakage, width, coefficients = optimize(tape, edges, zero)
    assert not edges and width == leakage == 0 and maximum == 1
    assert all(coefficients[1 << i] for i in range(dimension))
    assert max(abs(v) for k, v in coefficients.items() if k) <= -coefficients[0]
    assert tag == (1 << dimension) - 1 and tape.coefficient(tag=tag) == 1
    print(
        f"cube sites={dimension} spectral_rank={dimension} width={width} "
        f"coefficients={len(coefficients)} maximum={maximum} pair_updates={tape.pair_updates}"
    )


def leakage_replay():
    dimension, scale = 20, 1 << 20
    tape = cube(dimension, scale, True)
    edges, zero = tape.interaction_edges()
    tag, clipped, leakage, width, _ = optimize(tape, set(), zero)
    assert edges == {(0, 1)} and width == 0 and leakage == 1 << dimension
    assert clipped > 0 and clipped * clipped > leakage
    assert tape.coefficient(tag=tag) == scale + 1
    print(
        f"leakage sites={dimension} exact_edges={edges} clipped_max={clipped} "
        f"leakage={leakage} verified_mass={tape.coefficient(tag=tag)}"
    )


def native_replay():
    p, omega, cap, modulus = 97, 8, 4, 21
    powers = [pow(omega, i, p) for i in range(8)]
    raw = [(x + p // 2) % p - p // 2 for x in powers]
    layers, sink = digit_graph(raw, cap, modulus, 0, 0, 0)
    tape = Tape(layers, sink, range(3), (1, 0, -1))
    edges, zero = tape.interaction_edges()
    tag, maximum, leakage, width, coefficients = optimize(tape, edges, zero)
    assert tag == 3 and maximum == 1 and width == 2 and leakage == 0
    assert max(abs(v) for k, v in coefficients.items() if k) <= -coefficients[0]
    prefix = ()
    for _ in layers:
        for digit in range(-2, 3):
            if tape.coefficient(tag=tag, prefix=prefix + (digit,)) > 0:
                prefix += (digit,)
                break
        else:
            raise AssertionError("no child of a positive physical prefix")
    assert (
        dot(raw, prefix) == 0 and dot(powers, prefix) % p == 0 and energy(prefix) == cap
    )
    assert not any(any(x) for x in SplitBall(p, powers, cap - 1).fiber(0, cap - 1))
    print(
        f"native p={p} B={cap} tag={tag} max_mass={maximum} word={prefix} "
        f"pair_updates={tape.pair_updates} single_updates={tape.single_updates}"
    )


if __name__ == "__main__":
    sparse_cube_replay()
    leakage_replay()
    native_replay()
