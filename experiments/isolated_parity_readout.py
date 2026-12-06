"""Recover a native shortest word from score slices and binary parity prices.

Run with python3 experiments/isolated_parity_readout.py (requires python-flint).
The finite replay uses small ambient score-slice populations to certify the
moment recurrence exactly. Its cost depends on those populations. The selector
stores digit-product moments indexed by energy, score, and one parity bit.
The marked-only mode drops unpriced slices and verifies candidates. A missed
slice cannot certify emptiness. The separate order-9 run certifies the optimum.
Independent word enumeration takes place after both have returned a witness.
"""
from collections import Counter
from itertools import product
from math import comb, isqrt

from native_jump_direction import prony


def digit_code(i, digit, n, radius):
    """Interleave bits by significance, so adjacent bits usually mix sites."""
    value = digit + radius
    return sum(((value >> b) & 1) << (b * n + i)
               for b in range((2 * radius).bit_length()))


def digit_moments(n, p, omega, energy, mask, degree, work, encoding_radius=None):
    """Return (exact augmentation, modular moments) for each score and bit."""
    radius = isqrt(energy)
    if encoding_radius is None:
        encoding_radius = radius
    assert encoding_radius >= radius
    table = {(0, 0, 0): [1, [1] + [0] * degree]}
    for i in range(n):
        next_table = {}
        for digit in range(-radius, radius + 1):
            syndrome = digit * pow(omega, i, p) % p
            bit = (mask & digit_code(i, digit, n, encoding_radius)).bit_count() % 2
            shift = [[comb(j, h) * pow(syndrome, j-h, p) % p
                      for h in range(j+1)] for j in range(degree+1)]
            for (spent, score, parity), (count, old) in table.items():
                new_energy = spent + digit * digit
                if new_energy > energy:
                    continue
                key = (new_energy, score + (i+1)*digit, parity ^ bit)
                if key not in next_table:
                    next_table[key] = [0, [0] * (degree+1)]
                entry = next_table[key]
                entry[0] += count
                for j, row in enumerate(shift):
                    entry[1][j] = (entry[1][j] + sum(a*b for a, b in zip(row, old))) % p
                work["digit_transitions"] += 1
        table = next_table
        work["peak_dp_states"] = max(work["peak_dp_states"], len(table))
    work["dp_passes"] += 1
    work["max_moment_degree"] = max(work["max_moment_degree"], degree)
    return {(score, bit): value for (spent, score, bit), value in table.items()
            if spent == energy}


def origin_price(source, p, u, order, work, jump_cap=None):
    """Return c(0) modulo ord(u), using D(s)=c(s)-c(s/u) and its product."""
    total, moments = source
    if not total:
        return 0
    cap = 2 * total
    if total >= (p+1)//2 or len(moments) < 2 * cap:
        raise ValueError("Need centered integer weights and enough moments")
    assert pow(u, order, p) == 1 and all(pow(u, i, p) != 1 for i in range(1, order))
    sample = [value*(1-pow(u, j, p)) % p for j, value in enumerate(moments[:2*cap])]
    # Each of the two histograms has support <= total. Two proposals of support
    # <= cap with the same 2*cap moments coincide by the Vandermonde determinant.
    work["jump_attempts"] += 1
    jumps = next(prony(sample, p, cap if jump_cap is None else min(cap, jump_cap)), None)
    if jumps is None:
        return None
    assert 0 not in jumps and sum(jumps.values()) == 0
    product_value = 1
    for s, jump in jumps.items():
        product_value = product_value * pow(s, jump, p) % p
    # Product s^D(s) = u^(-sum_{s!=0} c(s)) = u^(c(0)-total).
    residue = next(i for i in range(order) if pow(u, i-total, p) == product_value)
    work["jump_prices"] += 1
    work["nonconstant_jumps"] += bool(jumps)
    work["max_jump_support"] = max(work["max_jump_support"], len(jumps))
    return residue


def box_energy_bound(n, p):
    # Two words in {0,...,side}^n share a syndrome.
    low, high = 0, 1 << ((p.bit_length()+n-1)//n)
    while high-low > 1:
        mid = (high+low)//2
        if (mid+1)**n > p:
            high = mid
        else:
            low = mid
    return n*high*high


def parity_basis(n, radius):
    bits = n*(2*radius).bit_length()
    return [(1 << i) ^ (1 << (i+1)) for i in range(bits-1)] + [1 << (bits-1)]


def decode(answers, n, radius):
    bits = answers[:]
    for i in reversed(range(len(bits)-1)):
        bits[i] ^= bits[i+1]
    return tuple(sum(bits[b*n+i] << b for b in range((2*radius).bit_length()))-radius
                 for i in range(n))


def valid(word, energy, score, p, omega):
    return (sum(x*x for x in word) == energy and energy > 0
            and sum((i+1)*x for i, x in enumerate(word)) == score
            and sum(x*pow(omega, i, p) for i, x in enumerate(word)) % p == 0)


def select(n, p, omega, u, order, bound):
    assert pow(omega, n, p) == p-1 and n & (n-1) == 0
    work = Counter()
    for energy in range(1, bound+1):
        scores = digit_moments(n, p, omega, energy, 0, 0, work)
        peak = max(v[0] for v in scores.values())
        if peak >= order:
            raise ValueError("Unmarked prices may wrap at the given order")
        shell = digit_moments(n, p, omega, energy, 0, 4*peak-1, work)
        any_hit = False
        for score, _ in sorted(scores, key=lambda key: (abs(key[0]), key[0])):
            population, _ = shell[score, 0]
            count = origin_price(shell[score, 0], p, u, order, work)
            assert count is not None
            any_hit |= bool(count)
            if count != 1:
                continue
            radius = isqrt(energy)
            masks = parity_basis(n, radius)
            answers = []
            for mask in masks:
                marked = digit_moments(n, p, omega, energy, mask, 4*population-1, work)
                source = marked.get((score, 1), (0, []))
                answers.append(origin_price(source, p, p-1, 2, work))
            word = decode(answers, n, radius)
            assert valid(word, energy, score, p, omega)
            return energy, score, population, word, len(masks), work
        if any_hit:
            raise ValueError("First occupied shell has no isolating score")
    raise AssertionError("Incumbent shell was missed")


def capped_bit(source, p, population_cap, jump_cap, work):
    if source[0] > population_cap:
        work["population_erasures"] += 1
        return None
    bit = origin_price(source, p, p-1, 2, work, jump_cap=jump_cap)
    if bit is None:
        work["jump_erasures"] += 1
    return bit


def marked_only(n, p, omega, bound, population_cap, jump_cap):
    """Return a minimum-energy verified candidate among the fully priced slices."""
    assert 0 < population_cap < (p+1)//2
    radius = isqrt(bound)
    masks = parity_basis(n, radius)
    work = Counter()
    for energy in range(1, bound+1):
        # Every pass serves every score. An absent parity-one slice is empty.
        tables = [digit_moments(n, p, omega, energy, mask, 4*population_cap-1,
                                work, radius) for mask in masks]
        work["peak_batched_score_bins"] = max(work["peak_batched_score_bins"],
                                               sum(map(len, tables)))
        scores = sorted({score for score, _ in tables[0]}, key=lambda t: (abs(t), t))
        winners = []
        for score in scores:
            answers = []
            for table in tables:
                source = table.get((score, 1), (0, []))
                bit = capped_bit(source, p, population_cap, jump_cap, work)
                if bit is None:
                    work["skipped_scores"] += 1
                    break
                answers.append(bit)
            else:
                word = decode(answers, n, radius)
                work["verified_trials"] += 1
                if valid(word, energy, score, p, omega):
                    winners.append((score, word))
        if winners:
            work["verified_words"] = len(winners)
            return energy, *winners[0], work
    return None


def walsh_subcube(n, p, omega, bound, energy, score, word, population_cap, jump_cap):
    """Read three projected bits using every certified observation; erase failures."""
    radius = isqrt(bound)
    directions = parity_basis(n, radius)[:3]
    size = 1 << len(directions)
    work, observation = Counter(), [0]*size
    observation[0] = 1  # The zero mask never has parity one.
    for j in range(1, size):
        mask = 0
        for i, direction in enumerate(directions):
            if j & (1 << i):
                mask ^= direction
        table = digit_moments(n, p, omega, energy, mask, 4*population_cap-1, work, radius)
        bit = capped_bit(table.get((score, 1), (0, [])), p, population_cap, jump_cap, work)
        if bit is not None:
            observation[j] = (-1)**bit
    spectrum = [sum(value * (-1)**((a & j).bit_count() % 2)
                    for j, value in enumerate(observation)) for a in range(size)]
    encoding = sum(digit_code(i, x, n, radius) for i, x in enumerate(word))
    projection = sum(((direction & encoding).bit_count() % 2) << i
                     for i, direction in enumerate(directions))
    assert spectrum[projection] == sum(value != 0 for value in observation)
    assert spectrum.count(spectrum[projection]) == 1 and 0 in observation
    print(f"Walsh audit: observations {observation}, spectrum {spectrum}, "
          f"unique projection {projection}, coefficient {spectrum[projection]}/{size}; {dict(work)}")


def main():
    n, p, omega = 4, 73, 10
    bound = box_energy_bound(n, p)
    assert pow(omega, n, p) == p-1
    fast = marked_only(n, p, omega, bound, population_cap=5, jump_cap=8)
    assert fast is not None
    hit_energy, hit_score, hit_word, marked_work = fast
    print(f"Marked-only: cap {bound}, first verified energy {hit_energy}, "
          f"score {hit_score}, word {hit_word}; {dict(marked_work)}")
    energy, score, population, word, masks, work = select(n, p, omega, u=2, order=9, bound=bound)
    assert hit_energy == energy
    print(f"native n={n} p={p} omega={omega}: NO energies 1..{energy-1}; "
          f"minimum {energy}, score {score}, population {population}, word {word}")
    print(f"{masks} binary basis masks, order-9 counts and order-2 bits; {dict(work)}")
    walsh_subcube(n, p, omega, bound, hit_energy, hit_score, hit_word,
                  population_cap=5, jump_cap=8)
    # First independent enumeration. Verify the full shell, not just the word.
    radius = isqrt(energy)
    feasible = [x for x in product(range(-radius, radius+1), repeat=n)
                if 0 < sum(a*a for a in x) <= energy
                and sum(a*pow(omega, i, p) for i, a in enumerate(x)) % p == 0]
    assert min(sum(a*a for a in x) for x in feasible) == energy
    assert [x for x in feasible if sum((i+1)*a for i, a in enumerate(x)) == hit_score] == [hit_word]
    assert [x for x in feasible if sum((i+1)*a for i, a in enumerate(x)) == score] == [word]
    print(f"PASS independent ball enumeration: {len(feasible)} minima, one at selected score")


if __name__ == "__main__":
    main()
