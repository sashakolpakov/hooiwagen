#!/usr/bin/env python3
"""Exact CVP in P_2 P_3 in Z[z]/(z^n+1), for dyadic n >= 4."""

from fractions import Fraction
from math import isqrt

# The images of 1, xi, xi^2, xi^3 modulo xi^2+xi+2 over F_3.
WEIGHTS = ((1, 0), (0, 1), (1, 2), (2, 2))


def traversal(n):
    if n < 4 or n & (n - 1):
        raise ValueError("n must be a power of two at least 4")
    width = n.bit_length() - 1
    return [int(format(i, f"0{width}b")[::-1], 2) for i in range(n)]


def belongs(word):
    n = len(word)
    h = n // 4
    if sum(word) % 2:
        return False
    for block in range(h):
        for component in range(2):
            residue = sum(WEIGHTS[k][component] * word[block + h*k] for k in range(4))
            if residue % 3:
                return False
    return True


def decode(numerators, denominator):
    """Return one closest vector, its squared distance, and measured work."""
    if denominator <= 0:
        raise ValueError("the target denominator must be positive")
    n = len(numerators)
    order = traversal(n)
    origin = (0, 0, 0)
    costs = {origin: 0}
    history = []
    peak = 1
    trials = 0
    for j, i in enumerate(order):
        w0, w1 = WEIGHTS[i // (n // 4)]
        end_block = j % 4 == 3
        lifts = []
        for residue in range(6):
            lower = residue + 6*((numerators[i] - residue*denominator) // (6*denominator))
            value = min((lower, lower+6), key=lambda x: abs(denominator*x-numerators[i]))
            lifts.append((value, (denominator*value-numerators[i])**2))
        following = {}
        parents = {}
        for state, prefix_cost in costs.items():
            parity, a, b = state
            for value, extra in lifts:
                trials += 1
                u = (a + w0*value) % 3
                v = (b + w1*value) % 3
                if end_block and (u or v):
                    continue
                successor = ((parity+value) % 2, u, v)
                total = prefix_cost + extra
                if successor not in following or total < following[successor]:
                    following[successor] = total
                    parents[successor] = state, value
        costs = following
        history.append(parents)
        peak = max(peak, len(costs))
    word = [0]*n
    state = origin
    for i, parents in zip(reversed(order), reversed(history)):
        state, word[i] = parents[state]
    score = sum((denominator*x-u)**2 for x, u in zip(word, numerators))
    if state != origin or not belongs(word) or score != costs[origin]:
        raise ArithmeticError("invalid reconstructed closest point")
    return word, Fraction(score, denominator**2), peak, trials


def multiply_by_generator(word, *, conjugate=False):
    """Multiply by 1 ± (xi+xi^3) as two signed cyclic shifts."""
    n = len(word)
    sign = -1 if conjugate else 1
    result = list(word)
    for shift in (n//4, 3*n//4):
        for i, value in enumerate(word):
            j = i + shift
            result[j % n] += sign * (value if j < n else -value)
    return result


def parity_decode(nums, den):
    # P_2 P_3 = g D_n, with g conjugate(g) = 3.
    target = multiply_by_generator(nums, conjugate=True)
    scale = 3*den
    even_word = [(2*u + scale)//(2*scale) for u in target]
    if sum(even_word) % 2:
        def added_cost(option):
            i, step = option
            error = scale*even_word[i] - target[i]
            return (error + step*scale)**2 - error**2
        i, step = min(((j, s) for j in range(len(nums)) for s in (-1, 1)),
                      key=added_cost)
        even_word[i] += step
    word = multiply_by_generator(even_word)
    if not belongs(word):
        raise ArithmeticError("invalid parity-decoder witness")
    return Fraction(sum((den*x-u)**2 for x, u in zip(word, nums)), den**2)


def direct_check(nums, den, cap):
    """Visit every integer point in the closed Euclidean ball in small degree."""
    squared = cap * den**2
    if squared.denominator != 1:
        raise ArithmeticError("unexpected denominator")
    word = [0]*len(nums)
    best = None

    def visit(i, spent):
        nonlocal best
        if i == len(nums):
            if belongs(word) and (best is None or spent < best):
                best = spent
            return
        radius = isqrt(squared.numerator - spent)
        lo = -((radius-nums[i]) // den)
        hi = (nums[i]+radius) // den
        for x in range(lo, hi+1):
            word[i] = x
            visit(i+1, spent + (den*x-nums[i])**2)
    visit(0, 0)
    if best != squared:
        raise ArithmeticError("direct enumeration disagreed")


def sample_target(n):
    seed = 17
    nums = []
    for _ in range(n):
        seed = (1664525*seed + 1013904223) % (1 << 32)
        nums.append((seed >> 16) % 97 - 48)
    return nums, 31


if __name__ == "__main__":
    print("degree | squared distance | peak states | coefficient trials")
    for size in (4, 8, 32, 128, 512, 1024):
        nums, den = sample_target(size)
        _, dist, peak, trials = decode(nums, den)
        if parity_decode(nums, den) != dist:
            raise ArithmeticError("parity decoder disagreed")
        if size <= 8:
            direct_check(nums, den, dist)
        print(f"{size:>6} | {str(dist):>16} | {peak:>11} | {trials:>18}")
