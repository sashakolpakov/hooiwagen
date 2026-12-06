"""Count the shortest shells at every degree-64 split prime in [2^16,2^17)."""

from collections import Counter, defaultdict
from itertools import combinations

from single_check_ternary_shell import gcd_degree, is_prime, root_of_order, shell_data


def normalized_counts(coords, p):
    """Count four and five signed-unit words by rotating one unit to 1."""
    h = list(coords)
    pairs = defaultdict(list)
    for j, u in enumerate(h):
        i = abs(coords[u])
        if i == 1:
            continue
        for v in h[j+1:]:
            k = abs(coords[v])
            if k != 1 and k != i:
                pairs[(u+v) % p].append((i, k))
    four = 0
    for u in h:
        i = abs(coords[u])
        if i != 1:
            four += sum(i not in pair for pair in pairs.get((-1-u) % p, ()))
    # A normalized quadruple is counted three times by its singleton.
    four_units, rem = divmod(len(h)*four, 4*3)
    assert rem == 0
    five = 0
    for s, bucket in pairs.items():
        other = pairs.get((-1-s) % p, ())
        for i, j in bucket:
            five += sum(i not in pair and j not in pair for pair in other)
    # Six ordered ways to partition the remaining four units into two pairs.
    five_units, rem = divmod(len(h)*five, 5*6)
    assert rem == 0
    doubled = len(h) if (-2) % p in coords else 0
    return four_units, five_units+doubled


def ordered_counts(powers, p):
    """Independent split at the third occupied index, in original coordinates."""
    pairs_before = Counter()
    four = five = 0
    for m, middle in enumerate(powers):
        tail = powers[m+1:]
        for sign in (-1, 1):
            shift = sign*middle
            for v in tail:
                four += pairs_before[(-shift-v) % p] + pairs_before[(-shift+v) % p]
            for u, v in combinations(tail, 2):
                five += (pairs_before[(-shift-u-v) % p] + pairs_before[(-shift-u+v) % p]
                         + pairs_before[(-shift+u-v) % p] + pairs_before[(-shift+u+v) % p])
        for u in powers[:m]:
            for s in (middle+u, middle-u, -middle+u, -middle-u):
                pairs_before[s % p] += 1
    # Grade five also includes a signed 2 in one position and a 1 in another.
    signed = {sign*u % p for sign in (-1, 1) for u in powers}
    five += sum((-2*u) % p in signed for u in signed)
    return four, five


def main():
    histogram = Counter()
    shell_bounds = {}
    for p in range(65537, 131072, 128):
        if not is_prime(p):
            continue
        w = root_of_order(p, 128)
        coords, _, degree, three = shell_data(64, p, w)
        assert gcd_degree(128, p) == degree
        four, five = normalized_counts(coords, p)
        assert ordered_counts([pow(w, i, p) for i in range(64)], p) == (four, five)
        first = next((k, size) for k, size in [(3, three), (4, four), (5, five)] if size)
        energy, count = first
        histogram[energy] += 1
        shell_bounds.setdefault(energy, []).append(count)
    print("squared minimum | number of primes | smallest and largest shell")
    for energy in sorted(histogram):
        shells = shell_bounds[energy]
        print(energy, histogram[energy], min(shells), max(shells), sep=" | ")
    assert histogram == {3: 2, 4: 46, 5: 41}


if __name__ == "__main__":
    main()
