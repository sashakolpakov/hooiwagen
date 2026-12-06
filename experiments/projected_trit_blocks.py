"""Joint prices for a split-prime checksum and trace trits, with a literal audit.

The first chart has H=identity. The second sends a+Xb to y=a+t*b and
has a nonzero vertical trit. Optional adjacent squared differences give
a second projected metric with overlapping blocks. Uses only the standard library.
"""

from itertools import pairwise, product
from math import isqrt


def evaluate(word, root, prime):
    value = 0
    for digit in reversed(word):
        value = (value * root + digit) % prime
    return value


def dot(row, word):
    return sum(a * b for a, b in zip(row, word, strict=True))


def energy(word, overlap):
    value = dot(word, word)
    if overlap:
        value += (word[0] + word[-1]) ** 2
        value += sum((a - b) ** 2 for a, b in pairwise(word))
    return value


def ball(dimension, cap, prefix=()):
    if dimension == 0:
        yield prefix
        return
    for digit in range(-isqrt(cap), isqrt(cap) + 1):
        yield from ball(dimension - 1, cap - digit * digit, prefix + (digit,))


def retain(table, key, cost, multiplicity):
    previous = table.get(key)
    if previous is None or cost < previous[0]:
        table[key] = cost, multiplicity
    elif cost == previous[0]:
        table[key] = cost, multiplicity + previous[1]


def prices_at_cap(prime, root, masks, cap, overlap):
    size = len(masks[0])
    # The two separator digits are identically zero in the additive metric.
    states = {((0, 0, 0), 0, 0): (0, 1)}
    transitions = 0
    peak = 1
    for j in range(size):
        step = pow(root, j, prime)
        new = {}
        for ((residue, u, v), first, prev), (cost, ways) in states.items():
            radius = isqrt(cap - cost)
            for digit in range(-radius, radius + 1):
                transitions += 1
                value = cost + digit * digit
                if overlap and j > 0:
                    value += (digit - prev) ** 2
                start = digit if j == 0 else first
                if overlap and j == size - 1:
                    value += (start + digit) ** 2
                if value > cap:
                    continue
                tag = (
                    (residue + step * digit) % prime,
                    (u + masks[0][j] * digit) % 3,
                    (v + masks[1][j] * digit) % 3,
                )
                boundary = (start, digit) if overlap and j < size - 1 else (0, 0)
                retain(new, (tag, *boundary), value, ways)
        states = new
        peak = max(peak, len(states))
    found = {tag[1:]: val for (tag, _, _), val in states.items() if tag[0] == 0}
    return found, transitions, peak


def all_prices(prime, root, masks, overlap):
    cap = 1
    work, peak = 0, 0
    while True:
        found, transitions, local_peak = prices_at_cap(prime, root, masks, cap, overlap)
        work += transitions
        peak = max(peak, local_peak)
        # Every omitted digit outside a tested interval already exceeds the cap
        # in one diagonal term. All nine bins are attainable on these inputs.
        if len(found) == 9:
            return found, cap, work, peak
        cap *= 2


def first_chart(prime, root, trace):
    masks = tuple(
        tuple(trace[i // 2] if i % 2 == side else 0 for i in range(8))
        for side in range(2)
    )
    found, cap, work, peak = all_prices(prime, root, masks, overlap=False)
    literal = {}
    viewed = 0
    for x in ball(8, cap):
        viewed += 1
        if evaluate(x, root, prime) == 0:
            trits = tuple(dot(row, x) % 3 for row in masks)
            retain(literal, trits, dot(x, x), 1)
    assert found == literal
    assert all(cost == 6 and ways == 2 for k, (cost, ways) in found.items() if any(k))
    print(
        "Identity projection, input p/root",
        prime,
        root,
        "prices",
        sorted(found.items()),
    )
    print(
        "cap, attempted DP transitions over all caps, peak states, literal audit words",
        cap,
        work,
        peak,
        viewed,
    )


def shear_chart(prime, root, trace, shifted_trace, overlap):
    # H(a,b)=a+t*b. H(P) is the full ideal (p,Y-theta), since (y,0) lifts
    # every y of zero evaluation. Varying b contributes the diagonal vertical
    # trit (u,u,u) to (Tr(y)+u,Tr(eta*y)+u,u), with u=Tr(b).
    theta = root * root % prime
    t = root if root <= prime // 2 else root - prime
    quotient, cap, work, peak = all_prices(
        prime, theta, (trace, shifted_trace), overlap
    )
    found = {
        (r, s, u): quotient[(r - u) % 3, (s - u) % 3]
        for r, s, u in product(range(3), repeat=3)
    }
    literal = {}
    viewed = 0
    for y in ball(4, cap):
        value = energy(y, overlap)
        if value > cap:
            continue
        # Literal finite representatives for the fibers of H and all original
        # trits. Tr(eta)=1, so these three choices cover every possible u.
        for b1 in (-1, 0, 1):
            b = (0, b1, 0, 0)
            a = tuple(z - t * v for z, v in zip(y, b, strict=True))
            x = tuple(digit for pair in zip(a, b, strict=True) for digit in pair)
            viewed += 1
            if evaluate(x, root, prime):
                continue
            # Read each trit from the physical a,b coefficients independently.
            r = (dot(trace, a) + (t + 1) * dot(trace, b)) % 3
            s = (dot(shifted_trace, a) + t * dot(shifted_trace, b) + dot(trace, b)) % 3
            u = dot(trace, b) % 3
            retain(literal, (r, s, u), value, 1)
    assert found == literal
    assert all(found[(u, u, u)] == (0, 1) for u in range(3))
    assert any(cost > 1 for cost, _ in found.values())
    print(
        "Shear chart, overlapping metric",
        overlap,
        "quotient tag prices",
        sorted(quotient.items()),
    )
    print(
        "verified full physical trit bins, cap, attempted DP transitions over all caps, peak states, canonical literal checks",
        len(literal),
        cap,
        work,
        peak,
        viewed,
    )
    return {k: v[0] for k, v in found.items()}


def interlaced_transfer(n, prime, root, trace, cap):
    """Read z=(2a+(1+Y)b,b) in physical order, retaining each open parity."""
    m = n // 2
    theta = root * root % prime
    extended_trace = [*trace, -trace[0]]
    digit_radius = isqrt(cap)
    radix = 2 * digit_radius + 1
    result, representatives = {}, {}
    work, peak = 0, 0
    for wrap in (0, 1):
        states = {(0, 0, 0, wrap, False): (0, 1, 0)}
        for i in range(n):
            j = i // 2
            weight = pow(theta, j, prime)
            a, b = 2 * trace[j], 0
            if i % 2:
                weight = weight * (2 * root - 1 - theta) % prime
                a, b = -2 * (trace[j] + extended_trace[j + 1]), trace[j]
            new = {}
            for (s, r, t, parity, nonzero), (cost, ways, path) in states.items():
                radius = isqrt(cap - cost)
                for digit in range(-radius, radius + 1):
                    work += 1
                    if i % 2 and digit % 2 != parity:
                        continue
                    boundary = digit % 2 if i % 2 else (digit + parity) % 2
                    key = (
                        (s + weight * digit) % prime,
                        (r + a * digit) % 3,
                        (t + b * digit) % 3,
                        boundary,
                        nonzero or digit != 0,
                    )
                    value = cost + digit * digit
                    prev = new.get(key)
                    if prev is None or value < prev[0]:
                        new[key] = value, ways, path * radix + digit + digit_radius
                    elif value == prev[0]:
                        new[key] = value, prev[1] + ways, prev[2]
            states = new
            peak = max(peak, len(states))
        for (s, r, t, parity, nonzero), (value, ways, path) in states.items():
            if s or parity != wrap or not nonzero:
                continue
            previous = result.get((r, t))
            retain(result, (r, t), value, ways)
            if previous is None or value < previous[0]:
                representatives[r, t] = path
    for (r, t), path in representatives.items():
        reversed_digits = []
        for _ in range(n):
            path, digit = divmod(path, radix)
            reversed_digits.append(digit - digit_radius)
        assert path == 0
        z = tuple(reversed(reversed_digits))
        e, odd = z[::2], z[1::2]
        twice_even = [e[j] - odd[j] - (odd[j - 1] if j else -odd[-1]) for j in range(m)]
        assert all(v % 2 == 0 for v in twice_even)
        even = [v // 2 for v in twice_even]
        word = tuple(c for pair in zip(even, odd, strict=True) for c in pair)
        assert evaluate(word, root, prime) == 0
        assert any(word) and dot(z, z) == result[r, t][0]
        assert (dot(even, trace) % 3, dot(odd, trace) % 3) == (r, t)
    return result, work, peak


def interlaced_literal(n, prime, root, trace, cap):
    """Enumerate original integer a,b through the positive transformed energy."""
    m = n // 2
    weights = [pow(root, i, prime) for i in range(n)]
    found = {}
    checked = 0

    def visit(j, prev, last, cost, residue, left, right):
        nonlocal checked
        if j == m:
            checked += 1
            if cost and residue % prime == 0:
                retain(found, (left % 3, right % 3), cost, 1)
            return
        slack = cap - cost
        radius = isqrt(slack)
        for b in [last] if j == m - 1 else range(-radius, radius + 1):
            if b * b > slack:
                continue
            rem = isqrt(slack - b * b)
            shift = b + prev
            # All a with |2a+b+prev| <= rem.
            for a in range(-((rem + shift) // 2), (rem - shift) // 2 + 1):
                visit(
                    j + 1,
                    b,
                    last,
                    cost + (2 * a + shift) ** 2 + b * b,
                    residue + a * weights[2 * j] + b * weights[2 * j + 1],
                    left + a * trace[j],
                    right + b * trace[j],
                )

    for last in range(-isqrt(cap), isqrt(cap) + 1):
        visit(0, -last, last, 0, 0, 0, 0)
    return found, checked


def interlaced_native():
    n, prime, root = 64, 257, 9
    assert pow(root, n, prime) == prime - 1
    # eta^(m/4) has order eight. The trace to F9 vanishes off multiples of
    # m/4 by the binomial minimal polynomial T^(m/4)-eta^(m/4).
    gap = n // 8
    trace = [
        (gap * (2, 1, 0, 1)[j // gap]) % 3 if j % gap == 0 else 0 for j in range(n // 2)
    ]
    cap, work, peak = 1, 0, 0
    while True:
        found, transitions, current_peak = interlaced_transfer(
            n, prime, root, trace, cap
        )
        work += transitions
        peak = max(peak, current_peak)
        if len(found) == 9:
            break
        cap *= 2
    audit, checked = interlaced_literal(
        n, prime, root, trace, max(c for c, _ in found.values())
    )
    assert found == audit
    minimum = min(c for c, _ in found.values())
    how_many = sum(count for c, count in found.values() if c == minimum)
    assert (minimum, how_many) == (6, 128)
    print("Interlaced n64 positive prices", sorted(found.items()))
    print(
        "native image index, cap, transitions across all caps, peak states, literal words, minimum and multiplicity",
        (2 ** (n // 2)) * prime,
        cap,
        work,
        peak,
        checked,
        minimum,
        how_many,
    )


def main():
    prime, root = 337, 191
    assert pow(root, 8, prime) == prime - 1
    # eta^2=eta+1 in F9, eta^4=-1. These are Tr(eta^j) and Tr(eta^(j+1)).
    trace, shifted_trace = (2, 1, 0, 1), (1, 0, 1, 1)
    first_chart(prime, root, trace)
    original = shear_chart(prime, root, trace, shifted_trace, False)
    overlapping = shear_chart(prime, root, trace, shifted_trace, True)
    assert any(overlapping[k] > original[k] for k in original)
    assert all(overlapping[k] >= original[k] for k in original)
    interlaced_native()


if __name__ == "__main__":
    main()
