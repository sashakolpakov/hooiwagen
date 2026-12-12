"""Exhaust the degree-two-part 3DM reduction fixtures by exact digit arithmetic."""

from collections import Counter
from itertools import product


def subsets(items):
    return [
        [item for i, item in enumerate(items) if mask & (1 << i)]
        for mask in range(1 << len(items))
    ]


def main():
    d = 2
    weights = (1, 2 * d + 1, (2 * d + 1) ** 2)
    triples = list(product(range(d), repeat=3))
    pos = {j: sum(x * w for x, w in zip(j, weights)) for j in triples}
    last = max(pos.values())
    cursor = 2 * (last + 1)
    multiplier = {0, last + 1}
    target_ones = set()
    free_count = 0
    for axis in range(3):
        kernel = {pos[j] for j in triples if j[axis] == 0}
        tests = {
            pos[j] for j in triples if all(j[k] == d - 1 for k in range(3) if k != axis)
        }
        width = last + max(kernel) + 1
        for offset in (cursor, cursor + width):
            multiplier.update(offset + j for j in kernel)
        target_ones.update(cursor + j for j in tests)
        target_ones.update(range(cursor + width, cursor + 2 * width))
        cursor += 2 * width
        free_count += width - len(tests)
    dummy = cursor
    cursor += 2 * len(triples)
    length = 1 << (cursor + last + 3).bit_length()
    multiplier.add(length - 1 - last)
    cap = 2 * len(triples) + free_count
    base = 2 + (cap + 1) * (1 + len(multiplier))
    powers = [base**i for i in range(length)]
    h = sum(powers[i] for i in multiplier)

    choices = subsets(triples)
    products = []
    for selected in choices:
        counts = Counter(a + pos[j] for a in multiplier for j in selected)
        digit_cost = len(selected) + sum(v * v for v in counts.values())
        matching = len(selected) == d and all(
            len({j[axis] for j in selected}) == d for axis in range(3)
        )
        products.append((set(selected), counts, digit_cost, matching))

    yes_masks = 0
    accepting_pairs = 0
    for allowed in choices:
        allowed = set(allowed)
        target = set(target_ones)
        for i, triple in enumerate(triples):
            if triple in allowed:
                target.update((pos[triple], last + 1 + pos[triple]))
            else:
                target.update((dummy + 2 * i, dummy + 2 * i + 1))
        c = sum(powers[i] for i in target)
        assert c * (base - 1) < h
        found = False
        for selected, counts, digit_cost, matching in products:
            cost = digit_cost + len(target) - 2 * sum(counts[i] for i in target)
            assert (cost <= cap) == (matching and selected <= allowed)
            if cost <= cap:
                assert cost == cap
                y_value = sum(powers[pos[j]] for j in selected)
                x_digits = {i: int(i in target) - counts[i] for i in target | counts.keys()}
                x_value = sum(powers[i] * x for i, x in x_digits.items())
                assert x_value + h * y_value == c
                assert sum(x*x for x in x_digits.values()) + len(selected) == cap
                accepting_pairs += 1
                found = True
        yes_masks += found
    assert (yes_masks, accepting_pairs) == (175, 256)
    print(f"L={length} t={base} K={cap} h_bits={h.bit_length()}")
    print(f"{len(choices)**2} mask/selection pairs, {yes_masks} yes masks, "
          f"{accepting_pairs} accepting pairs")


if __name__ == "__main__":
    main()
