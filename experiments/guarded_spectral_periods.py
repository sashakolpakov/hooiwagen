"""Learn a shared Walsh support span from literal pair shifts."""

from itertools import product

from congruence_dither_anchors import SplitBall, dot, energy
from guarded_carry_moments import proves_target, shift, translation
from guarded_walsh_selection import (
    START,
    add,
    audit_language,
    digit_graph,
    pair_moments,
)
from native_switch_affine_hole import normals


class CollisionBank:
    def __init__(self, graph, sink, sites, weights):
        self.graph = graph
        self.sink = sink
        self.sites = sites
        self.weights = weights
        self.degree = max(map(len, weights)) - 1
        self.cache = {}
        self.updates = 0

    def price(self, prefix, difference):
        difference = difference >> len(prefix) << len(prefix)
        key = prefix, difference
        if key not in self.cache:
            moments, updates = pair_moments(
                self.graph, self.sink, self.sites, prefix, difference, self.degree
            )
            size = self.degree + 1
            self.cache[key] = sum(
                a * b * moments[size * i + j]
                for poly in self.weights
                for i, a in enumerate(poly)
                if a
                for j, b in enumerate(poly)
                if b
            )
            self.updates += updates
        return self.cache[key]

    def outside_energy(self, prefix, normal):
        remaining = len(self.sites) - len(prefix)
        prefix_mask = sum(bit << i for i, bit in enumerate(prefix))
        parity = (prefix_mask & normal).bit_count() % 2
        if not (normal >> len(prefix)):
            return self.price(prefix, 0) * 2**remaining if parity else 0
        total = self.price(prefix, 0) - (-1) ** parity * self.price(prefix, normal)
        assert total >= 0
        return total * 2 ** (remaining - 1)


def learn_span(bank, rank_cap):
    basis = {}
    while True:
        for normal in normals(basis, len(bank.sites)):
            if bank.outside_energy((), normal):
                break
        else:
            return tuple(basis.values())
        if len(basis) >= rank_cap:
            return None
        prefix = ()
        for _ in bank.sites:
            prefix += (0,) if bank.outside_energy(prefix + (0,), normal) else (1,)
        assert bank.outside_energy(prefix, normal)
        mask = sum(bit << i for i, bit in enumerate(prefix))
        while mask.bit_length() - 1 in basis:
            mask ^= basis[mask.bit_length() - 1]
        assert mask
        basis[mask.bit_length() - 1] = mask


def quotient_suffix(graph, sink, sites, basis, order):
    steps = {
        site: sum(((mask >> i) & 1) << j for j, mask in enumerate(basis))
        for i, site in enumerate(sites)
    }
    suffix = [{sink: {0: (1,) + (0,) * order}}]
    zero = (0,) * (order + 1)
    for i in reversed(range(len(graph))):
        layer = {}
        for node, moves in graph[i].items():
            table = {}
            for head, digit, raw in moves:
                step = steps.get(i, 0) if digit < 0 else 0
                for tag, moments in suffix[-1][head].items():
                    destination = tag ^ step
                    table[destination] = add(
                        table.get(destination, zero),
                        shift(moments, translation(raw, order)),
                    )
            layer[node] = table
        suffix.append(layer)
    suffix.reverse()
    return suffix, steps


def lift_positive(graph, sink, suffix, steps, tag, target, degree):
    node, accumulated = START, -target
    word = []
    for i, layer in enumerate(graph):
        for head, digit, raw in sorted(layer[node], key=lambda arc: arc[1]):
            remaining = tag ^ (steps.get(i, 0) if digit < 0 else 0)
            moments = suffix[i + 1][head].get(remaining)
            if moments is None:
                continue
            centered = shift(moments, translation(accumulated + raw, 2 * degree + 2))
            if proves_target(centered, degree):
                node, accumulated, tag = head, accumulated + raw, remaining
                word.append(digit)
                break
        else:
            raise AssertionError("positive quotient prefix has no positive child")
    assert (node, accumulated, tag) == (sink, 0, 0)
    return tuple(word)


def audit(graph, sink, sites, basis, signed_only, degree, expected_count):
    weights_by_sign = {}
    words = audit_language(graph, sink)
    assert len(words) == expected_count
    for word, raw in words:
        tag = sum(int(word[site] < 0) << i for i, site in enumerate(sites))
        weights = (
            (1 - raw * raw,)
            if signed_only
            else tuple(raw**j for j in range(2 * degree + 3))
        )
        weights_by_sign[tag] = add(
            weights_by_sign.get(tag, (0,) * len(weights)), weights
        )
    support = []
    for mask in range(1 << len(sites)):
        coeff = (0,) * len(weights)
        for tag, row in weights_by_sign.items():
            coeff = add(coeff, row, (-1) ** (tag & mask).bit_count())
        if any(coeff):
            support.append(mask)
    assert not any(
        (mask & normal).bit_count() % 2
        for normal in normals(
            {mask.bit_length() - 1: mask for mask in basis}, len(sites)
        )
        for mask in support
    )
    direct_basis = {}
    for mask in support:
        while mask.bit_length() - 1 in direct_basis:
            mask ^= direct_basis[mask.bit_length() - 1]
        if mask:
            direct_basis[mask.bit_length() - 1] = mask
    assert len(direct_basis) == len(basis)
    if expected_count == 16:
        assert len(weights_by_sign) == 16 and all(
            mask.bit_count() % 2 == 0 for mask in basis
        )
    if signed_only:
        tested_width = 1 if expected_count == 16 else 2
        for width in range(1, tested_width + 1):
            for masks in product(range(1, 1 << len(sites)), repeat=width):
                for target in product((0, 1), repeat=width):
                    assert (
                        sum(
                            row[0]
                            for tag, row in weights_by_sign.items()
                            if tuple((tag & mask).bit_count() % 2 for mask in masks)
                            == target
                        )
                        <= 0
                    )


def replay(modulus, sites, degree, alphabets, expected_count, expected_rank):
    prime, omega, cap = 97, 8, 4
    powers = [pow(omega, i, prime) for i in range(8)]
    raw = [(w + prime // 2) % prime - prime // 2 for w in powers]
    graph, sink = digit_graph(raw, cap, modulus, 0, 0, 0, alphabets)
    order = 2 * degree + 2
    weights = ((1, 0, -1),) if not degree else translation(0, order)
    bank = CollisionBank(graph, sink, sites, weights)
    basis = learn_span(bank, len(sites))
    assert basis is not None and len(basis) == expected_rank
    suffix, steps = quotient_suffix(graph, sink, sites, basis, order)
    above = [
        tag
        for tag, moments in suffix[0][START].items()
        if proves_target(moments, degree)
    ]
    assert above
    if degree:
        assert not any(
            proves_target(moments, lower)
            for moments in suffix[0][START].values()
            for lower in range(degree)
        )
    tag = min(above)
    word = lift_positive(graph, sink, suffix, steps, tag, 0, degree)
    assert energy(word) == cap and dot(raw, word) == 0
    native = {x for x in SplitBall(prime, powers, cap).fiber(0, cap) if any(x)}
    assert word in native and min(map(energy, native)) == cap
    audit(graph, sink, sites, basis, not degree, degree, expected_count)
    print(
        f"p={prime} B={cap} M={modulus} literal_bits={len(sites)} rank={len(basis)} "
        f"basis={basis} bank_degree={degree} collision_prices={len(bank.cache)} "
        f"pair_updates={bank.updates} positive_quotient_bins={len(above)}"
    )
    print(f"  tag={tag} word={word}")


if __name__ == "__main__":
    replay(21, (0, 1, 2), 0, None, 54, 3)
    fixed = (0, 1, 3, 5)
    replay(2, fixed, 0, [(-1, 1) if i in fixed else (0,) for i in range(8)], 16, 3)
    replay(9, (0, 1, 2), 2, None, 136, 3)
