"""Exact probabilities for a child-orbit initialization of the native tower."""

from fractions import Fraction
from math import isqrt


def ball(dimension, budget):
    if dimension == 0:
        yield ()
        return
    radius = isqrt(budget)
    for digit in range(-radius, radius + 1):
        for tail in ball(dimension - 1, budget - digit * digit):
            yield (digit,) + tail


def energy(word):
    return sum(digit * digit for digit in word)


def shift(word):
    return (-word[-1],) + word[:-1]


def orbit(word):
    points = [word]
    following = shift(word)
    while following != word:
        points.append(following)
        following = shift(following)
    return points


def evaluate(word, root, prime):
    value = 0
    for digit in reversed(word):
        value = (value * root + digit) % prime
    return value


def right_completions(left, root, prime, cap):
    """Enumerate the nonconstant right coefficients and solve for the constant."""
    half_root = root * root % prime
    required = -evaluate(left, half_root, prime) * pow(root, -1, prime)
    checked = 0
    matches = []
    for tail in ball(len(left) - 1, cap):
        checked += 1
        residue = (required - half_root * evaluate(tail, half_root, prime)) % prime
        radius = isqrt(cap - energy(tail))
        first = -radius + (residue + radius) % prime
        for constant in range(first, radius + 1, prime):
            right = (constant,) + tail
            if any(left) or any(right):
                matches.append(right)
    return matches, checked


def interleave(left, right):
    return tuple(digit for pair in zip(left, right) for digit in pair)


def main():
    n, prime, root = 8, 337, 191
    assert pow(root, n, prime) == prime - 1
    initial = (1,) + (0,) * (n // 2 - 1)
    # Input-only proposal, before any closest-point or energy computation.
    # One right signed unit is free. Select a different right position and
    # solve the native equation there. Keep the choice registers as tags.
    half_root = pow(root, 2, prime)
    proposals = []
    for pivot in range(n // 2):
        pivot_weight = root * pow(half_root, pivot, prime) % prime
        for other in range(n // 2):
            if other == pivot:
                continue
            for sign in (-1, 1):
                rhs = -1 - root * sign * pow(half_root, other, prime)
                solved = rhs * pow(pivot_weight, -1, prime) % prime
                right = [0] * (n // 2)
                right[other] = sign
                right[pivot] = (solved + prime // 2) % prime - prime // 2
                word = interleave(initial, right)
                assert evaluate(word, root, prime) == 0
                proposals.append(word)

    right_budget = 0
    total_tails = 0
    while True:
        matches, checked = right_completions(initial, root, prime, right_budget)
        total_tails += checked
        if matches:
            break
        right_budget += 1
    witness = interleave(initial, min(matches))
    minimum = energy(witness)
    left_orbit = orbit(initial)
    parent_orbit = orbit(witness)
    # Simultaneous lower rotations are exactly the even parent rotations.
    assert [word[::2] for word in parent_orbit[::2]] == left_orbit
    assert all(evaluate(x, root, prime) == 0 for x in parent_orbit)
    assert all(energy(x) == minimum for x in parent_orbit)

    # Independently check every native word through the resulting cap.
    verified = {x for x in ball(n, minimum) if any(x) and evaluate(x, root, prime) == 0}
    assert verified == set(parent_orbit)
    hits = sum(energy(x) == minimum for x in proposals)
    assert Fraction(hits, len(proposals)) == Fraction(1, 24)
    # With character exp(2*pi*i/(4*n)), check phases as integer exponents.
    zero = (0,) * n
    modulus = 4 * n
    phases = {}
    for j, word in enumerate(parent_orbit):
        phases[(word, zero)] = -2 * j % modulus
        phases[(zero, word)] = (-2 * j - 1) % modulus
    for (left, right), exponent in phases.items():
        assert (phases[(shift(right), left)] + 1) % modulus == exponent
        assert energy(left) + energy(right) == minimum
    print(f"raw compatible seed: {hits}/{len(proposals)} tags give a minimum")
    probability = Fraction(sum(energy(x) == minimum for x in parent_orbit[::2]),
                           len(left_orbit))
    print(f"first compatible right energy {right_budget}, {total_tails} right tails tried")
    print(f"representative {witness}, squared norm {minimum}")
    print(f"{len(left_orbit)} child orientations, minimum probability {probability}")
    print(f"{len(parent_orbit)} signed rotations, all native minima through {minimum}")


if __name__ == "__main__":
    main()
