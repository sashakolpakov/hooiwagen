"""Exact certificate for the two nonreciprocal minima of a fixed degree-eight filter."""

from math import isqrt


FILTER = (386, 220, 220, -41, -95, -189, -108, -54, 51)
COMPANION = (678, -386, -166, 386)
F = (1, -1, 0, 1)
REVERSE = F[::-1]


def convolution(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def squared_norm(x):
    return sum(i * i for i in x)


def connected_ball(kernel, cap, mass_bound):
    """All normalized connected integer polynomials with convolution cost <= cap."""
    radius = len(kernel) - 1
    words = set()
    nodes = 0

    def visit(word, prefix_cost, mass, zeros):
        nonlocal nodes
        nodes += 1
        if zeros == radius or mass == mass_bound:
            last = len(word)
            while last and word[last - 1] == 0:
                last -= 1
            trimmed = word[:last]
            # Tail after the current position must also be priced.
            exact_cost = squared_norm(convolution(trimmed, kernel))
            if exact_cost <= cap:
                words.add((trimmed, exact_cost))
            return
        tail = sum(x * y for x, y in zip(reversed(word), kernel[1:]))
        room = isqrt(cap - prefix_cost)
        max_digit = isqrt(mass_bound - mass)
        lo = max(-max_digit, -((tail + room) // kernel[0]))
        hi = min(max_digit, (room - tail) // kernel[0])
        if not word:
            lo = max(lo, 1)
        for digit in range(lo, hi + 1):
            value = tail + kernel[0] * digit
            visit(word + (digit,), prefix_cost + value * value, mass + digit * digit,
                  zeros + 1 if digit == 0 else 0)

    visit((), 0, 0, 0)
    return nodes, words


def main():
    product = convolution(FILTER, COMPANION)
    lower = abs(product[0]) - sum(map(abs, product[1:]))
    upper = sum(map(abs, COMPANION))
    cap = squared_norm(convolution(F, FILTER))
    mass_bound = cap * upper**2 // lower**2
    assert (cap, lower, upper, mass_bound) == (276744, 158352, 1616, 28)
    nodes, words = connected_ball(FILTER, cap, mass_bound)
    assert words == {(F, cap), (REVERSE, cap)}
    print(f'Minimum squared {cap}; coefficient squared norm through cap <= {mass_bound}')
    print(f'{nodes} visited prefixes; normalized connected ball: {sorted(words)}')
    print(f'All dyadic n > {(len(FILTER)-1)*mass_bound}: exactly 4n vectors.')


if __name__ == '__main__':
    main()
