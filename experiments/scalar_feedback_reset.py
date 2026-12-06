"""Reset a single rounded scalar check after a failed native evaluation.

Standard-library replay on a split-prime input. A fixed RNG seed makes the
draws reproducible. Each decision is exact for every choice of valid draws.
The independent control visits the physical ball after the search.
"""

from math import isqrt
from random import Random

from rounded_syndrome_cuts import centered, select_word


def rounded_row(powers, prime, scalar, modulus):
    numerators = [modulus * centered(scalar * a, prime) for a in powers]
    row = [(2 * x + prime) // (2 * prime) for x in numerators]
    assert all(2 * abs(prime * v - x) <= prime for v, x in zip(row, numerators))
    return row


def reset_query(powers, prime, bound, exact, rng):
    modulus = 1 << (16 * bound - 1).bit_length()
    failures = []
    rounds = []
    while True:
        draws = screens = 0
        while True:
            scalar = rng.randrange(1, prime)
            draws += 1
            for residue in failures:
                screens += 1
                if abs(centered(scalar * residue, prime)) * modulus <= bound * prime:
                    break
            else:
                break
        row = rounded_row(powers, prime, scalar, modulus)
        word, peak = select_word(len(powers), bound, modulus, [row], exact)
        residue = (None if word is None else
                   sum(a * v for a, v in zip(powers, word)) % prime)
        rounds.append((modulus, scalar, residue, peak, draws, screens))
        if residue is None or residue == 0:
            return word, rounds
        assert residue not in failures and modulus <= bound * prime
        assert abs(centered(scalar * residue, prime)) * modulus <= bound * prime
        failures.append(residue)
        modulus *= 2


def reference(powers, prime, cap):
    """Get the lexicographically first native word of each energy directly."""
    minima = [None] * (cap + 1)
    tested = 0

    def visit(i, prefix, energy, residue):
        nonlocal tested
        if i == len(powers):
            tested += 1
            if energy and residue % prime == 0 and minima[energy] is None:
                minima[energy] = tuple(prefix)
            return
        limit = isqrt(cap - energy)
        for digit in range(-limit, limit + 1):
            prefix.append(digit)
            visit(i + 1, prefix, energy + digit * digit, residue + powers[i] * digit)
            prefix.pop()

    visit(0, [], 0, 0)
    return minima, tested


def main():
    n, prime, omega = 8, 337, 191
    assert pow(omega, n, prime) == prime - 1
    powers = [pow(omega, i, prime) for i in range(n)]
    rng = Random(0)
    decisions = []
    bound = 1
    while True:
        word, rounds = reset_query(powers, prime, bound, True, rng)
        decisions.append((word, rounds))
        print(f"shell {bound}: {'NO' if word is None else 'YES'}, "
              f"failed residues {[r[2] for r in rounds[:-1]]}, "
              f"final modulus {rounds[-1][0]}")
        if word is not None:
            break
        bound += 1
    ball, ball_rounds = reset_query(powers, prime, bound, False, rng)
    expected, tested = reference(powers, prime, bound)
    for e, (got, _) in enumerate(decisions, start=1):
        assert (None if got is None else tuple(got)) == expected[e]
    assert bound == 6 and tuple(ball) == min(f for f in expected if f is not None)
    assert any(len(rounds) > 1 for _, rounds in decisions)
    all_rounds = [r for _, rounds in decisions for r in rounds] + ball_rounds
    assert any(r[4] > 1 for r in all_rounds)
    print(f"PASS n={n} p={prime} omega={omega} minimum={bound} word={word}")
    print(f"shells plus ball: {len(all_rounds)} one-row tables, "
          f"{sum(r[4] for r in all_rounds)} draws, "
          f"{sum(r[5] for r in all_rounds)} prior-residue screens, "
          f"peak {max(r[3] for r in all_rounds)} states; {tested} control words")


if __name__ == "__main__":
    main()
