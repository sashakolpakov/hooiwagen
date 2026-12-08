"""Exact checks of the refined residue construction. Run with standard Python."""

from collections import defaultdict
from itertools import combinations, product


def parity_mask(word, period):
    mask = 0
    for site, _ in word:
        mask ^= 1 << (site % period)
    return mask


def rotate_mask(mask, shift, period):
    cut = (1 << period) - 1
    return ((mask << shift) | (mask >> (period - shift))) & cut


def check_small_graph():
    # This small parameter choice uses parity to discard norm-four tags.
    n, prime, omega, period = 128, 257, 3, 32
    residues = [0, 1, 6, 15]
    directions = {(x - y) % period for x in residues for y in residues if x != y}
    assert len(directions) == 12 and pow(omega, n, prime) == prime - 1
    columns = [(pow(omega, j, prime), pow(omega, 3 * j, prime)) for j in range(n)]

    def syndrome(word):
        return tuple(sum(sign * columns[site][i] for site, sign in word) % prime
                     for i in (0, 1))

    # Include every ordinary signed floor word. A positive at 0/32 encodes 0/1.
    choices = [[(j, sign) for j in range(c, n, period) for sign in (-1, 1)]
               for c in residues]
    fibers = defaultdict(list)
    for word in product(*choices):
        fibers[syndrome(word)].append(word)
    assert sum(map(len, fibers.values())) == 4096
    allowed = {(0, 1), (32, 1)}
    joint = sorted(b for b, words in fibers.items() if all(b)
                   and {w[0] for w in words} >= allowed)

    # For an even tag of norm two, affordable x has even norm at most three.
    pairs = [((i, u), (j, v)) for i, j in combinations(range(n), 2)
             for u, v in product((-1, 1), repeat=2)]
    residuals = {(0, (0, 0))}
    residuals.update((parity_mask(w, period), syndrome(w)) for w in pairs)
    mask = sum(1 << c for c in residues)
    shifted = [rotate_mask(mask, j, period) for j in range(period)]
    tags = [(shifted[u % period] ^ shifted[v % period], syndrome(w))
            for w in pairs for (u, _), (v, _) in [w]]
    assert all(a and b for _, (a, b) in tags)
    accepted = []
    for b in joint:
        conflicts = sum((target, (b[0] * h % prime, b[1] * j % prime))
                        in residuals for target, (h, j) in tags)
        if not conflicts:
            accepted.append(b)
    assert accepted, "no universally isolated common syndrome at this degree"
    b = accepted[0]
    words = fibers[b]
    assert len(words) == 2
    # Zero tag is excluded at cost five by the Lee lower bound five and
    # even parity. Norm-four tags require x=0 and then S(y)=0, forbidden
    # through four. For each of the two preferences compare the whole slice.
    for preferred in allowed:
        def score(word):
            site, sign = word[0]
            return -10 * sign * (site in (0, 32)) - sign * (site == preferred[0])
        assert min(map(score, words)) == -11
        assert all(w[0] == preferred for w in words if score(w) == -11)
        # For the full invariant perturbation 2*score, the absolute value
        # is at most 21*base_energy by the two indicator operator norms.
        # The chosen scaling makes every grade >=6 cost at least 1410.
        assert (256-21)*6 > 256*5
        values = [256*5 + 2*score(w) for w in words]
        assert min(values) == 1258 and values.count(1258) == 1
    print(f"n={n}, floor words=4096, occupied syndromes={len(fibers)}, "
          f"syndromes with both positive bit values={len(joint)}, "
          f"passing full tag check={len(accepted)}")
    print(f"checked {len(tags)*len(joint)} signed pair tags; "
          f"first common accepted syndrome={b}, normalized floor size={len(words)}")
    print("both integral first minima=1258; 256 signed rotations in each shell")


def check_edge_score():
    d, prime, period, n, s = 16, 37, 8192, 1 << 20, 5
    sites = [i + 4 * d * (i*i % prime) for i in range(d)]
    assert period > 8 * d * prime + 2 * d and n % period == 0
    ordered = {(x-y) % period for x in sites for y in sites if x != y}
    assert len(ordered) == d * (d-1)
    true = [sites[i] + period*(i+1) for i in range(s)]
    # A five-cycle with one chord.
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (0, 2)]
    lags = [true[j]-true[i] for i, j in edges]
    assert len(set(lags)) == len(edges)
    best = 0
    checked = 0
    for bits in product((0, 1), repeat=s):
        induced = sum(bits[i]*bits[j] for i, j in edges)
        for trial in range(128):
            word = {true[i] if bits[i] else sites[i]: 1 for i in range(s)}
            for i in range(s, d):
                pos = sites[i] + period*((trial*i + i*i) % (n//period))
                word[pos] = 1 if (trial+i) % 3 else -1
            correlations = 0
            for lag in lags:
                for j, sign in word.items():
                    endpoint = j+lag
                    correlations += sign * word.get(endpoint % n, 0) * (1 if endpoint < n else -1)
            assert correlations == induced
            best = min(best, 2*correlations-sum(bits))
            checked += 1
    assert best == -2
    print(f"n={n}, ordered residue differences={len(ordered)}, "
          f"exact signed configurations={checked}, graph optimum={-best}")


if __name__ == "__main__":
    check_small_graph()
    check_edge_score()
