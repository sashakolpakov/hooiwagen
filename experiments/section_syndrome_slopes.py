"""Blindly recover shared slopes on section menus with a one-generator quotient."""

from itertools import product

from paired_foreign_views import ball, energy, evaluate

P, N, OMEGA = 65537, 16, 2


def center(a):
    return (a + P // 2) % P - P // 2


def source(kind):
    """Public fixture producer. The selector receives only its physical edges."""
    slope = P // 23 + 17
    generator = pow(OMEGA, 3, P)
    sections = []
    for j in range(N):
        weight = pow(OMEGA, j, P)
        inverse = pow(weight, -1, P)
        menus = []
        for digit in (0, -1, 1):
            du = digit if kind == "collinear" else (j + 3) * digit * digit
            u = center(inverse * (2 + j + du))
            w = center(inverse * generator * (digit + int(j == 0)))
            arm = []
            for a, b in product(range(2), repeat=2):
                # Each arm has two independent rational edit directions. Mod p
                # the image is a point except for one in the moving-arm case.
                move = (
                    int(kind == "full" or (kind == "moving" and j == 0)) * a * inverse
                )
                change = int(kind == "full") * b * generator * inverse
                first = u + move + a * P * 2**60
                second = slope * (u + move) + w + change + b * P * 2**63
                arm.append((first, second))
            menus.append(arm)
        sections.append(menus)
    return sections


def line(row):
    a, b = row
    return b * pow(a, -1, P) % P if a % P else None


def diff(a, b):
    return tuple((x - y) % P for x, y in zip(a, b))


def summaries(sections):
    base, differences, variations = [], [], set()
    for j, section in enumerate(sections):
        weight = pow(OMEGA, j, P)
        records = []
        for arm in section:
            pairs = [tuple(weight * x % P for x in edge) for edge in arm]
            records.append(pairs[0])
            variations.update(diff(row, pairs[0]) for row in pairs[1:])
        base.append(records[0])
        differences.append([diff(v, records[0]) for v in records])
    variations.discard((0, 0))
    return base, differences, variations


def slopes(base, differences, variations, bound=1):
    if variations:
        return {line(v) for v in variations} - {None}
    rows = list({z for section in differences for z in section} - {(0, 0)})
    anchor = tuple(sum(v[i] for v in base) % P for i in (0, 1))
    if not rows:
        return {line(anchor)} - {None}
    v = rows[0]
    independent = next((z for z in rows if (v[0] * z[1] - v[1] * z[0]) % P), None)
    if independent is not None:
        # At the true slope both projected values are bounded multiples of g.
        w = independent
        return {
            line(tuple(c * v[i] - a * w[i] for i in (0, 1)))
            for a in range(-bound, bound + 1)
            for c in range(-bound, bound + 1)
            if a or c
        } - {None}
    options = {line(v)}
    if all(z == v or z == tuple(-x % P for x in v) for z in rows):
        for k in range(-len(base), len(base) + 1):
            options.add(line(tuple(anchor[i] + k * v[i] for i in (0, 1))))
    return options - {None}


def price(sections, base, differences, variations, slope, bound=1):
    def quotient(row):
        return (row[1] - slope * row[0]) % P

    if any(quotient(row) for row in variations):
        return None
    offsets = [[quotient(v) for v in row] for row in differences]
    first = next((d for section in offsets for d in section if d), 0)
    scores = []
    for coeff in range(1, bound + 1):
        generator = first * pow(coeff, -1, P) % P
        letters = (
            {z * generator % P: z for z in range(-bound, bound + 1)}
            if generator
            else {0: 0}
        )
        if all(d in letters for row in offsets for d in row):
            result = bellman(sections, base, offsets, slope, generator, letters)
            if result:
                scores.append(result)
    return min(scores) if scores else None


def bellman(sections, base, offsets, slope, generator, letters):
    # A state is one integer offset sum and whether the emitted word is nonzero.
    table = {(0, False): (0, ())}
    max_states = 1
    for j, section in enumerate(sections):
        nxt = {}
        for (counter, used), (cost, prefix) in table.items():
            for d, arm in zip(offsets[j], section):
                for u, v in arm:
                    z = v - center(slope) * u
                    key = (counter + letters[d], used or bool(z))
                    if key not in nxt or cost + z * z < nxt[key][0]:
                        nxt[key] = (cost + z * z, (*prefix, z))
        table = nxt
        max_states = max(max_states, len(table))
    origin = sum(v - slope * u for u, v in base)
    winners = [
        value
        for (k, used), value in table.items()
        if used and not (origin + k * generator) % P
    ]
    return (min(winners), max_states) if winners else None


def main():
    for kind in ("moving", "independent", "collinear", "full"):
        sections = source(kind)
        bound = 1
        if kind == "full":
            for section in sections:
                for arm in section:
                    base_edge, first, second, _ = arm
                    x, y = diff(first, base_edge)
                    a, b = diff(second, base_edge)
                    assert (x * b - y * a) % P
            # Switch to individual edge defects after the arm-level span fails.
            sections = [
                [[edge] for arm in section for edge in arm] for section in sections
            ]
            bound = 2
        first_bounds = [
            [u * pow(OMEGA, j, P) % P for arm in section for u, _ in arm]
            for j, section in enumerate(sections)
        ]
        assert 0 < sum(map(min, first_bounds)) <= sum(map(max, first_bounds)) < P
        base, differences, variations = summaries(sections)
        candidates = slopes(base, differences, variations, bound)
        results = [
            (s, out)
            for s in candidates
            if (out := price(sections, base, differences, variations, s, bound))
        ]
        slope, ((cost, word), states) = min(results, key=lambda item: item[1][0])
        assert cost == 5 and energy(word) == cost and evaluate(word, P, OMEGA) == 0
        baseline_cost = sum(
            (arm[0][1] - center(slope) * arm[0][0]) ** 2
            for section in sections
            for arm in section[:1]
        )
        assert baseline_cost > cost
        print(
            f"{kind}: {len(candidates)} slopes, {len(results)} priceable; best {slope}, "
            f"energy {cost}, peak states {states}, baseline {baseline_cost}, "
            f"word {[(j, x) for j, x in enumerate(word) if x]}"
        )
    counts = [0] * 6
    for word in ball(N, 5):
        if any(word) and not evaluate(word, P, OMEGA):
            counts[energy(word)] += 1
    assert counts == [0, 0, 0, 0, 0, 32]
    assert pow(OMEGA, N, P) == P - 1
    print(
        f"{12**N} path presentations; independent native shell counts through five {counts[1:]}"
    )


if __name__ == "__main__":
    main()
