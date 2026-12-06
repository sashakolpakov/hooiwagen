"""Acquire sparse Walsh support and optimize its phases through a small syndrome."""

from fractions import Fraction

from guarded_walsh_selection import START, prefix_energy
from walsh_interaction_envelope import Tape


def acquire_spectrum(tape, limit):
    assert tape.site_masks == {i: 1 << i for i in range(len(tape.layers))}
    coefficients = {}
    pending = [((), 0)]
    queries = updates = 0
    while pending:
        prefix, mask = pending.pop()
        square_mass, work = prefix_energy(
            tape.layers, tape.sink, tape.polynomial, prefix
        )
        queries += 1
        updates += work
        if not square_mass:
            continue
        if len(prefix) == tape.dimension:
            if len(coefficients) == limit:
                raise ValueError(
                    "the number of supported frequencies exceeds the paid cap"
                )
            value = tape.coefficient(mask)
            assert value * value == square_mass
            coefficients[mask] = value
            continue
        pending.append((prefix + (1,), mask | (1 << len(prefix))))
        pending.append((prefix + (0,), mask))
    return coefficients, queries, updates


def binary_relations(masks):
    pivots = {}
    relations = []
    for j, mask in enumerate(masks):
        expression = 1 << j
        while mask:
            i = mask.bit_length() - 1
            if i in pivots:
                row, combination = pivots[i]
                mask ^= row
                expression ^= combination
            else:
                pivots[i] = mask, expression
                break
        if not mask:
            relations.append(expression)
    return pivots, relations


def syndrome(relations, word):
    return sum(((row & word).bit_count() % 2) << i for i, row in enumerate(relations))


def maximize_phases(coefficients, dimension, relation_cap):
    terms = tuple(
        (mask, value) for mask, value in sorted(coefficients.items()) if mask and value
    )
    pivots, relations = binary_relations(mask for mask, _ in terms)
    if len(relations) > relation_cap:
        raise ValueError("the measured relation dimension exceeds the paid cap")
    preferred = sum(1 << i for i, (_, value) in enumerate(terms) if value < 0)
    desired = syndrome(relations, preferred)
    costs = {0: (0, 0)}
    updates = 0
    for i, (_, value) in enumerate(terms):
        bit = 1 << i
        increment = syndrome(relations, bit)
        following = costs.copy()
        for state, (cost, changes) in costs.items():
            new_state = state ^ increment
            candidate = cost + abs(value)
            old = following.get(new_state)
            if old is None or candidate < old[0]:
                following[new_state] = candidate, changes | bit
            updates += 2
        costs = following
    loss, changes = costs[desired]
    phases = preferred ^ changes
    tag = 0
    for i, (mask, combination) in sorted(pivots.items()):
        if ((mask & tag).bit_count() + (combination & phases).bit_count()) % 2:
            tag |= 1 << i
    for i, (mask, _) in enumerate(terms):
        assert (mask & tag).bit_count() % 2 == ((phases >> i) & 1)
    total = coefficients.get(0, 0) + sum(abs(value) for _, value in terms) - 2 * loss
    return tag, Fraction(total, 1 << dimension), len(pivots), len(relations), updates


def dense_interaction_tape(dimension):
    # One running parity and one remembered bit suffice for the written language.
    layers, states = [], {START}
    for i in range(dimension):
        layer, following = {}, set()
        for parity, previous, unused in states:
            children = []
            for bit in (0, 1):
                running = parity ^ bit
                memory = bit if i == 1 else previous
                value = (-1) ** bit if i else 0
                if i == 2:
                    value -= 2 * (-1) ** (bit ^ previous)
                if i + 1 == dimension:
                    value += (-1) ** running
                head = START if i + 1 == dimension else (running, memory, unused)
                children.append((head, -bit, value))
                following.add(head)
            layer[parity, previous, unused] = tuple(children)
        layers.append(layer)
        states = following
    return Tape(layers, START, range(dimension), (1 - dimension, 1, 0))


def main():
    dimension = 16
    tape = dense_interaction_tape(dimension)
    spectrum, queries, pair_updates = acquire_spectrum(tape, dimension + 5)
    tag, maximum, rank, nullity, syndrome_updates = maximize_phases(
        spectrum, dimension, 2
    )
    assert len(spectrum) == dimension + 2 and rank == dimension and nullity == 1
    assert (1 << dimension) - 1 in spectrum
    assert max(abs(value) for mask, value in spectrum.items() if mask) <= -spectrum[0]
    assert maximum == tape.coefficient(tag=tag) == 1
    print(
        f"dimension={dimension} support={len(spectrum)} rank={rank} relations={nullity} "
        f"tag={tag} verified_mass={maximum}"
    )
    print(
        f"prefix_queries={queries} pair_updates={pair_updates} "
        f"coefficient_and_tag_updates={tape.single_updates} syndrome_updates={syndrome_updates}"
    )


if __name__ == "__main__":
    main()
