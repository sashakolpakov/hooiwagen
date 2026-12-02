"""Price and verify exact integer-shell cuts for (2+i) Z[i], using the stdlib.

Run with python3 experiments/symmetric_shell_pricing.py.
"""

import json
from math import isqrt


def price_shell(prices, energy):
    """Maximize the integer linear price at exactly the supplied squared energy."""
    values = {0: 0}
    predecessors = []
    for price in prices:
        next_values = {}
        choices = {}
        for used, value in values.items():
            limit = isqrt(energy - used)
            for coefficient in range(-limit, limit + 1):
                total = used + coefficient * coefficient
                score = value + price * coefficient
                if total not in next_values or score > next_values[total]:
                    next_values[total] = score
                    choices[total] = (used, coefficient)
        values = next_values
        predecessors.append(choices)
    if energy not in values:
        return None
    used = energy
    word = []
    for choices in reversed(predecessors):
        used, coefficient = choices[used]
        word.append(coefficient)
    word.reverse()
    assert used == 0 and sum(k * k for k in word) == energy
    assert sum(p * k for p, k in zip(prices, word)) == values[energy]
    return values[energy], tuple(word)


def scaled_frame(z):
    """Return 5 Bz in real coordinates for B=(1,(2-i)/5,...,(2-i)/5)."""
    x, y = z
    return (5 * x, 5 * y) + (2 * x + y, 2 * y - x) * 15


def orbit(z):
    x, y = z
    return ((x, y), (-y, x), (-x, -y), (y, -x))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def first_shell_word(dimension, energy, cuts):
    """Recover one word satisfying every cut, or exhaust the reachable states."""
    initial = (0, (0,) * len(cuts))
    states = {initial: None}
    layers = []
    for i in range(dimension):
        next_states = {}
        for previous in states:
            used, partial = previous
            limit = isqrt(energy - used)
            # A fixed tie rule independent of the check and the generated cuts.
            choices = range(-limit, limit + 1) if i % 2 == 0 else range(limit, -limit - 1, -1)
            for k in choices:
                totals = tuple(v + k * normal[i] for v, (normal, _) in zip(partial, cuts))
                assert all(abs(v) <= energy for v in totals)
                key = (used + k * k, totals)
                if key not in next_states:
                    next_states[key] = (previous, k)
        states = next_states
        layers.append(states)
    for final in states:
        used, totals = final
        if used == energy and all(v <= bound for v, (_, bound) in zip(totals, cuts)):
            word = []
            state = final
            for layer in reversed(layers):
                state, k = layer[state]
                word.append(k)
            assert state == initial
            return tuple(reversed(word))
    return None


def adaptive_search(cap, denominator, squared_scale):
    """Search successive shells without an initial normal or coefficient list."""
    shells = []
    for energy in range(1, cap + 1):
        cuts = []
        rounds = []
        shell = {"energy": energy, "rounds": rounds, "price_calls": 0}
        shells.append(shell)
        while True:
            trial = first_shell_word(2, energy, cuts)
            if trial is None:
                shell["status"] = "NO"
                break
            prices = scaled_frame(trial)
            record = {"trial": trial}
            rounds.append(record)
            if all(t % denominator == 0 for t in prices):
                shell["status"] = "YES"
                return shells, trial
            result = price_shell(prices, squared_scale * energy)
            shell["price_calls"] += 1
            if result is None:
                shell["status"] = "NO"
                record["empty_cube_shell"] = True
                break
            support, _ = result
            bound = support // (denominator * squared_scale)
            assert bound < energy
            cuts.append((trial, bound))
            record.update({"scaled_support": support, "integer_bound": bound})
    return shells, None


def main():
    original_energy = 5
    frame_squared_scale = 4
    denominator = 5
    shell = original_energy * frame_squared_scale
    # Check B†B=4 from the Gram of its two real columns.
    u, v = scaled_frame((1, 0)), scaled_frame((0, 1))
    assert dot(u, u) == dot(v, v) == denominator**2 * frame_squared_scale
    assert dot(u, v) == 0
    adaptive, witness = adaptive_search(original_energy, denominator, frame_squared_scale)
    assert [s["status"] for s in adaptive] == ["NO", "NO", "NO", "NO", "YES"]
    assert [s["price_calls"] for s in adaptive] == [4, 4, 0, 4, 1]

    words = [(a, b) for a in range(-isqrt(original_energy), isqrt(original_energy) + 1)
             for b in range(-isqrt(original_energy), isqrt(original_energy) + 1)
             if a * a + b * b == original_energy]
    compatible = {x for x in words if all(t % denominator == 0 for t in scaled_frame(x))}
    assert compatible == set(orbit((2, 1)))
    assert set(words) - compatible == set(orbit((2, -1)))

    invalid_support, invalid_optimizer = price_shell(scaled_frame((2, -1)), shell)
    valid_support, valid_optimizer = price_shell(scaled_frame((2, 1)), shell)
    assert invalid_support == 85 and valid_support == 100
    assert valid_optimizer == tuple(t // denominator for t in scaled_frame((2, 1)))

    # For a compatible x, <5Bz,Bx> = 20 <z,x>. Round down using integrality.
    remaining = set(words)
    cuts = []
    for direction in orbit((2, -1)):
        support, _ = price_shell(scaled_frame(direction), shell)
        assert support == invalid_support
        bound = support // (denominator * frame_squared_scale)
        assert bound == 4
        before = remaining
        remaining = {x for x in before if dot(direction, x) <= bound}
        assert before - remaining == {direction}
        cuts.append({"direction": direction, "integer_bound": bound})
    assert remaining == compatible
    assert witness in compatible
    # Cross-check the adaptive certificate only after its witness has returned.
    for shell_result in adaptive:
        energy = shell_result["energy"]
        limit = isqrt(energy)
        survivors = {(a, b) for a in range(-limit, limit + 1) for b in range(-limit, limit + 1)
                     if a * a + b * b == energy}
        genuine = {x for x in survivors if all(t % denominator == 0 for t in scaled_frame(x))}
        for record in shell_result["rounds"]:
            trial = record["trial"]
            assert trial in survivors
            if "integer_bound" in record:
                survivors = {x for x in survivors if dot(trial, x) <= record["integer_bound"]}
                assert trial not in survivors and genuine <= survivors
            elif record.get("empty_cube_shell"):
                assert not genuine
                survivors.clear()
        if shell_result["status"] == "NO":
            assert not survivors
        else:
            assert witness in survivors

    print(json.dumps({
        "original_squared_energy": original_energy,
        "integer_cube_squared_energy": shell,
        "price_denominator": denominator,
        "invalid_direction_scaled_support": invalid_support,
        "invalid_direction_integer_optimizer": invalid_optimizer,
        "valid_direction_scaled_support": valid_support,
        "valid_direction_integer_optimizer": valid_optimizer,
        "rotated_cuts": cuts,
        "surviving_words": sorted(remaining),
        "adaptive_shells": adaptive,
        "adaptive_witness": witness,
        "adaptive_price_calls": sum(s["price_calls"] for s in adaptive),
    }, indent=2))


if __name__ == "__main__":
    main()
