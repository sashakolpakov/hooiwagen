"""Compare common-threshold and independent rounding at native guide midpoints."""

from itertools import product

from congruence_dither_anchors import SplitBall, dot, energy, native_rows, subtract
from flint import fmpz_mat
from isometric_intersection_fold import native_basis


def signed_rotations(word):
    for _ in range(2 * len(word)):
        yield word
        word = (-word[-1], *word[:-1])


def rotate(word, steps):
    n = len(word)
    sign = -1 if steps % (2 * n) >= n else 1
    split = n - steps % n
    return tuple(-sign * digit for digit in word[split:]) + tuple(
        sign * digit for digit in word[:split]
    )


def endpoint(word, upper):
    return tuple((digit + upper) // 2 for digit in word)


def rounded_words(guide):
    choices = [tuple(sorted({digit // 2, (digit + 1) // 2})) for digit in guide]
    yield from product(*choices)


def replay(n, p, omega, rows):
    orbit = tuple(pow(omega, i, p) for i in range(2 * n))
    powers = orbit[:n]
    assert orbit[n] == p - 1
    incumbent = min(map(energy, rows))
    budget = incumbent - 1
    half_cap = (budget + 1) // 2
    guides = sorted(
        {
            g
            for row in rows
            if energy(row) <= incumbent + 1
            for g in signed_rotations(row)
        }
    )
    assert all(dot(powers, guide) % p == 0 for guide in guides)

    # The complete query lists and candidate words use only the input incumbent.
    companion = SplitBall(p, powers, half_cap)
    named = {}
    raw_keys = set()
    endpoints = 0
    reached = 0
    outputs = set()
    for guide in guides:
        for upper in (0, 1):
            anchor = endpoint(guide, upper)
            if energy(anchor) > half_cap:
                continue
            endpoints += 1
            key = dot(powers, anchor) % p
            raw_keys.add(key)
            canonical, step = min(
                (key * factor % p, j) for j, factor in enumerate(orbit)
            )
            if canonical not in named:
                named[canonical] = list(companion.fiber(canonical, half_cap))
            found = set()
            for lift in named[canonical]:
                difference = subtract(anchor, rotate(lift, -step))
                if 0 < energy(difference) <= budget:
                    found.add(difference)
            reached += bool(found)
            outputs.update(found)

    # Audit the shell and all independently rounded pairs separately.
    minima = set(SplitBall(p, powers, budget).fiber(0, budget)) - {(0,) * n}
    assert len(minima) == 32 and {energy(f) for f in minima} == {budget}
    assert outputs <= minima
    expected_outputs = set()
    all_cube_outputs = set()
    nonempty_guide_patterns = []
    for guide in guides:
        successful = 0
        for anchor in rounded_words(guide):
            if energy(anchor) > half_cap:
                continue
            found = set()
            is_endpoint = anchor in (endpoint(guide, 0), endpoint(guide, 1))
            for minimum in minima:
                if energy(subtract(anchor, minimum)) <= half_cap:
                    found.add(minimum)
                    all_cube_outputs.add(minimum)
                    if is_endpoint:
                        expected_outputs.add(minimum)
            successful += bool(found)
        if successful:
            nonempty_guide_patterns.append(
                (successful, sum(digit % 2 for digit in guide))
            )

    assert outputs == expected_outputs
    print(f"n={n}, p={p}, incumbent={incumbent}, certified minimum={budget}")
    print(
        f"{len(guides)} guide orientations, {endpoints} endpoint addresses, "
        f"{len(raw_keys)} keys in {len(named)} orbits, {reached} winning addresses"
    )
    print(
        f"{len(outputs)} physical minima recovered with both half costs at most {half_cap}"
    )
    print(
        f"independent rounding can expose {len(all_cube_outputs)} physical minima "
        f"from {len(nonempty_guide_patterns)} guide orientations"
    )
    return len(guides), reached, nonempty_guide_patterns, len(all_cube_outputs)


def main():
    n, p, omega = 16, 4166689, 3129791
    rows = native_rows(p, tuple(pow(omega, i, p) for i in range(n)))
    assert replay(n, p, omega, rows) == (160, 4, [(1, 7)] * 32, 32)

    p, omega = 47809, 3069
    reduced = fmpz_mat(native_basis(n, p, omega)).lll(
        delta=0.75, eta=0.51, gram="exact"
    )
    rows = [tuple(map(int, word)) for word in reduced.tolist()]
    guide_count, reached, _, cube_outputs = replay(n, p, omega, rows)
    assert guide_count == 416 and reached == 0 and cube_outputs == 32


if __name__ == "__main__":
    main()
