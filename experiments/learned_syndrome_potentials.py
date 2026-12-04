"""Learn a common slope and one unknown state-potential coefficient from edge rows."""

from itertools import combinations

from section_syndrome_slopes import OMEGA, N, P, center


def source():
    layers = []
    for i in range(N):
        weight = pow(OMEGA, i, P)
        steps = []
        for prev in range(2) if i else (0,):
            for after in range(2) if i + 1 < N else (0,):
                for noise in (-1, 0, 1):
                    first = center((3 + prev + after + i) * pow(weight, -1, P))
                    second = (P // 23 + 17) * first + OMEGA * after - prev + noise
                    # The exposed potential at state c of layer i is 7*omega^i*c.
                    change = 7 * weight * (OMEGA * after - prev) % P
                    row = (first * weight % P, change, second * weight % P)
                    steps.append((prev, after, first, second, row))
        layers.append(steps)
    return layers


def candidate_solutions(rows):
    solutions = {(0, 0)}
    for a, b, c in rows:
        if a:
            solutions.add((c * pow(a, -1, P) % P, 0))
        elif b:
            solutions.add((0, c * pow(b, -1, P) % P))
    for (a, b, c), (d, e, f) in combinations(rows, 2):
        det = (a * e - b * d) % P
        if det:
            inv = pow(det, -1, P)
            solutions.add(((c * e - b * f) * inv % P, (a * f - c * d) * inv % P))
    return solutions


def price(layers, slope, control):
    states = {(0, False): (0, ())}
    for layer in layers:
        nxt = {}
        for prev, after, u, v, (a, b, c) in layer:
            if (a * slope + b * control - c) % P:
                continue
            digit = v - center(slope) * u
            for used in (False, True):
                if (prev, used) not in states:
                    continue
                cost, prefix = states[prev, used]
                key = (after, used or bool(digit))
                if key not in nxt or cost + digit * digit < nxt[key][0]:
                    nxt[key] = (cost + digit * digit, (*prefix, digit))
        if not nxt:
            return None
        states = nxt
    return states.get((0, True))


def main():
    layers = source()
    rows = sorted({row for layer in layers for *_, row in layer})
    sols = candidate_solutions(rows)
    costs = []
    for slope, control in sols:
        result = price(layers, slope, control)
        if result:
            cost, word = result
            assert not sum(pow(OMEGA, i, P) * c for i, c in enumerate(word)) % P
            costs.append((cost, slope, control, word))
    cost, slope, control, word = min(costs)
    assert cost == 5 and 7 * control % P == 1
    assert all(result[0] > 5 for result in costs if not result[2])
    print(
        f"{sum(map(len, layers))} edges, {len(rows)} equations, {len(sols)} parameter pairs, "
        f"{len(costs)} yielding nonzero outputs, best energy {cost} at {(slope, control)}; "
        f"{sum(v[0] <= 5 for v in costs if not v[2])} hits at zero potential"
    )
    print([(i, x) for i, x in enumerate(word) if x])


if __name__ == "__main__":
    main()
