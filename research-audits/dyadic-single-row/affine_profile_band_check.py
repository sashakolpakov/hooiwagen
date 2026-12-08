"""Exact three-lag profile search for the degree-uniform A_M metric, M >= 2."""

from collections import defaultdict
from itertools import combinations, product


def some_parameter_satisfies(inequalities):
    """Test slope * M + constant >= 0 for an integer M >= 2."""
    lower = 2
    upper = None
    for slope, constant in inequalities:
        if slope > 0:
            lower = max(lower, -(constant // slope))
        elif slope < 0:
            bound = constant // (-slope)
            upper = bound if upper is None else min(upper, bound)
        elif constant < 0:
            return False
    return upper is None or lower <= upper


def can_be_positive(t, a, b, c):
    # Evaluate 16^3 P(j/16) in integers, where P(2cos(theta)) is the profile.
    scale = 16
    samples = (
        c * j**3 + b * j**2 * scale + (a - 3*c) * j * scale**2
        + (t - 2*b) * scale**3
        for j in range(-2*scale, 2*scale + 1)
    )
    curvature = abs(a) + 4*abs(b) + 9*abs(c)
    return 256 * min(samples) + curvature * scale**3 >= 0


def search_profiles():
    survivors = []
    considered = 0
    for t in range(1, 5):
        for a, b, c in product(range(-t, t+1), repeat=3):
            slope = 138*t + 136*a + 36*b - 104*c
            constant = 66*t + 68*a + 18*b - 52*c
            through_cap = ((slope, constant-1), (138-slope, 66-constant))
            if not some_parameter_satisfies(through_cap):
                continue
            considered += 1
            if can_be_positive(t, a, b, c):
                survivors.append(((t, a, b, c), (slope, constant)))
    return considered, survivors


def find_three_term_lift(profile, degree):
    # At coefficient energy three, each occupied position has coefficient ±1.
    # Require an exact Laurent identity so the returned factor works upstairs.
    t, *lags = profile
    target = {0: t}
    for lag, coefficient in enumerate(lags, start=1):
        target[lag] = target[-lag] = coefficient
    for j, k in combinations(range(1, degree), 2):
        for b, c in product((-1, 1), repeat=2):
            word = ((0, 1), (j, b), (k, c))
            norm = defaultdict(int)
            for i, x in word:
                for h, y in word:
                    norm[i-h] += x*y
            if {i: x for i, x in norm.items() if x} == target:
                return word
    raise AssertionError("no degree-uniform three-term lift was found")


if __name__ == "__main__":
    count, survivors = search_profiles()
    assert count == 117
    assert survivors == [
        ((1, 0, 0, 0), (138, 66)),
        ((3, -1, -1, 1), (138, 60)),
    ]
    word = find_three_term_lift(survivors[1][0], 64)
    print(f"{count} candidate tuples, {count-len(survivors)} positivity exclusions")
    print(f"Surviving profiles and energies (slope, constant): {survivors}")
    print(f"Recovered word (power, coefficient): {word}")
