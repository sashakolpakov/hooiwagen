"""Read native score-slice origin parity from an alternating Toeplitz rank.

Run: python3 experiments/reciprocal_parity_rank.py (uses python-flint).
The selector evaluates the digit product before constructing any histogram.
Binary Frobenius supplies the remaining characters from the evaluated ones.
"""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from isolated_parity_readout import box_energy_bound, decode, digit_code, parity_basis, valid


class BinaryField:
    def __init__(self, modulus):
        self.modulus = modulus
        self.degree = modulus.bit_length()-1
        self.size = 1 << self.degree

    def mul(self, a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            b >>= 1
            a <<= 1
            if a & self.size:
                a ^= self.modulus
        return c

    def power(self, a, j):
        result = 1
        while j:
            if j & 1:
                result = self.mul(result, a)
            a = self.mul(a, a)
            j >>= 1
        return result

    def rank(self, matrix):
        pivots = {}
        for row in matrix:
            row = list(row)
            for j in range(len(row)):
                if not row[j]:
                    continue
                if j not in pivots:
                    inverse = self.power(row[j], self.size-2)
                    pivots[j] = [self.mul(a, inverse) for a in row]
                    break
                scale = row[j]
                row = [x ^ self.mul(scale, y) for x, y in zip(row, pivots[j])]
        return len(pivots)


class Characters:
    def __init__(self, p, field, root, cap):
        self.p, self.field, self.root = p, field, root
        assert root != 1 and field.power(root, p) == 1
        self.indices = {}
        representatives = set()
        for j in range(1, 2*cap):
            for k in (j % p, -j % p):
                if k == 0:
                    continue
                orbit = [k]
                while (2*orbit[-1]) % p != k:
                    orbit.append((2*orbit[-1]) % p)
                rep = min(orbit)
                self.indices[k] = (rep, (-orbit.index(rep)) % len(orbit))
                representatives.add(rep)
        self.reps = sorted(representatives)
        self.positions = {k: i for i, k in enumerate(self.reps)}

    def value(self, evaluations, k):
        rep, exponent = self.indices[k % self.p]
        return self.field.power(evaluations[self.positions[rep]], 1 << exponent)

    def data(self, source, cap):
        """All entries, including augmentation parity, are linear in the mask."""
        total, evaluations = source
        data = [total % 2]
        for j in range(1, 2*cap):
            value = (self.value(evaluations, j) ^ self.value(evaluations, -j)
                     if j % self.p else 0)
            data.append(value)
        return tuple(data)

    def rank_bit(self, data):
        size = len(data)
        # T_ij=b_(i-j)=b_|i-j| has zero diagonal and is alternating, so its
        # rank is even on every input. For t odd reciprocal pairs, T=V P V^T
        # where P swaps reciprocal atoms. If 2t<=size, V has a left inverse
        # and rank=2t. In that case c(0)=augmentation+t modulo 2.
        matrix = [[data[abs(i-j)] if i != j else 0 for j in range(size)] for i in range(size)]
        rank = self.field.rank(matrix)
        assert rank % 2 == 0
        return (data[0] + rank//2) % 2, rank

    def read(self, source, cap):
        return self.rank_bit(self.data(source, cap))


def digit_product(n, omega, bound, mask, chars, work):
    """Evaluate every score and energy of one mask at all requested characters."""
    radius = isqrt(bound)
    table = {(0, 0, 0): [1, [1]*len(chars.reps)]}
    for i in range(n):
        next_table = {}
        for digit in range(-radius, radius+1):
            powers = [chars.field.power(chars.root, k*digit*pow(omega, i, chars.p) % chars.p)
                      for k in chars.reps]
            bit = (mask & digit_code(i, digit, n, radius)).bit_count() % 2
            for (e, score, par), (count, old) in table.items():
                spent = e + digit*digit
                if spent > bound:
                    continue
                key = (spent, score+(i+1)*digit, par ^ bit)
                if key not in next_table:
                    next_table[key] = [0, [0]*len(powers)]
                entry = next_table[key]
                entry[0] += count
                for j, val in enumerate(old):
                    entry[1][j] ^= chars.field.mul(val, powers[j])
                work["digit_transitions"] += 1
        table = next_table
        work["peak_dp_states"] = max(work["peak_dp_states"], len(table))
    work["batched_digit_passes"] += 1
    return table


def select(n, omega, bound, chars, cap):
    masks = parity_basis(n, isqrt(bound))
    work = Counter()
    tables = [digit_product(n, omega, bound, mask, chars, work) for mask in masks]
    work["stored_score_bins"] = sum(map(len, tables))
    empty = (0, [0]*len(chars.reps))
    for energy in range(1, bound+1):
        winners = []
        scores = {score for e, score, _ in tables[0] if e == energy}
        for score in sorted(scores, key=lambda t: (abs(t), t)):
            bits = []
            for table in tables:
                source = table.get((energy, score, 1), empty)
                total = source[0]
                if total > cap:  # Certify the odd-pair cap by the digit-product population.
                    work["erased_scores"] += 1
                    break
                if total:
                    bit, rank = chars.read(source, min(cap, total))
                    work["rank_prices"] += 1
                    work["max_rank"] = max(work["max_rank"], rank)
                else:
                    bit = 0
                bits.append(bit)
            else:
                word = decode(bits, n, isqrt(bound))
                work["word_checks"] += 1
                if valid(word, energy, score, chars.p, omega):
                    winners.append((score, word))
        if winners:
            work["verified_words"] = len(winners)
            return energy, *winners[0], work, tables
    raise ValueError("No fully priced basis yielded a valid word")


def walsh(values):
    """In-place unnormalized Walsh transform in binary-index order."""
    stride = 1
    while stride < len(values):
        for block in range(0, len(values), 2*stride):
            for i in range(block, block+stride):
                a, b = values[i], values[i+stride]
                values[i], values[i+stride] = a+b, a-b
        stride *= 2


def full_mask_sweep(n, omega, bound, chars, answer):
    energy, score, verified_word, _, tables = answer
    radius, max_cap = isqrt(bound), 3
    masks = parity_basis(n, radius)
    size = 1 << len(masks)
    slot = chars.field.degree
    empty = (0, [0]*len(chars.reps))

    def packed(source):
        return sum(value << (slot*j) for j, value in enumerate(chars.data(source, max_cap)))

    # The marked indicator of a word is a linear functional of the mask
    # over GF(2). Thus the same holds for every binary-field Fourier value.
    basis = [packed(table.get((energy, score, 1), empty)) for table in tables]
    all_data = [0]*size
    gray, data = 0, 0
    for i in range(1, size):
        change = i & -i
        gray ^= change
        data ^= basis[change.bit_length()-1]
        all_data[gray] = data

    # Make new digit-product evaluations for fixed mixed masks, independently
    # of Gray summation, without knowledge of any feasible word.
    audit_work = Counter()
    for choice in (size//3, size//5, size-1):
        mask = 0
        for i, direction in enumerate(masks):
            if choice & (1 << i):
                mask ^= direction
        direct = digit_product(n, omega, bound, mask, chars, audit_work)
        assert all_data[choice] == packed(direct.get((energy, score, 1), empty))

    encoded = sum(digit_code(i, x, n, radius) for i, x in enumerate(verified_word))
    true_index = sum(((mask & encoded).bit_count()%2) << i for i, mask in enumerate(masks))
    print(f"Full Walsh sweep: {size} masks from {len(basis)} reused transfers, "
          f"{size-1} Gray XORs and {audit_work['batched_digit_passes']} direct audit passes")
    for cap in range(1, max_cap+1):
        entries = 2*cap
        key_mask = (1 << (entries*slot))-1
        cache, values = {}, []
        for data in all_data:
            key = data & key_mask
            if key not in cache:
                row = tuple((key >> (j*slot)) & (chars.field.size-1) for j in range(entries))
                bit, _ = chars.rank_bit(row)
                cache[key] = 1 if bit == 0 else -1
            values.append(cache[key])
        walsh(values)
        peak = max(map(abs, values))
        runners = max((abs(v) for v in values if abs(v) < peak), default=0)
        peaks = [i for i, value in enumerate(values) if abs(value) == peak]
        decodes = [decode([(i >> j) & 1 for j in range(len(basis))], n, radius) for i in peaks]
        hits = [x for x in decodes if valid(x, energy, score, chars.p, omega)]
        # The peak search and word checks do not consult true_index.
        target = values[true_index]
        print(f"  K={cap}: distinct rank inputs={len(cache)}, target coefficient={target}/{size}, "
              f"wrong bits={(size-target)//2}, |peak|={peak} ({len(peaks)} ties), "
              f"next={runners}, valid peak words={hits}")


def reference(n, omega, bound, chars, cap, answer):
    """Only now enumerate integer words. Check the optimum and actual parity ranks."""
    energy, selected_score, word, _, tables = answer
    radius = isqrt(bound)
    masks = parity_basis(n, radius)
    bins = defaultdict(Counter)
    minima = []
    for x in product(range(-radius, radius+1), repeat=n):
        spent = sum(z*z for z in x)
        if not 0 < spent <= bound:
            continue
        s = sum(z*pow(omega, i, chars.p) for i, z in enumerate(x)) % chars.p
        if s == 0 and spent <= energy:
            assert spent == energy
            minima.append(x)
        score = sum((i+1)*z for i, z in enumerate(x))
        encoding = sum(digit_code(i, z, n, radius) for i, z in enumerate(x))
        for i, mask in enumerate(masks):
            if (mask & encoding).bit_count() % 2:
                bins[i, spent, score][s] += 1
    assert word in minima
    assert [x for x in minima if sum((i+1)*a for i, a in enumerate(x)) == selected_score] == [word]
    cancellation, failed, checked = None, None, 0
    for (i, e, t), counts in sorted(bins.items(), key=lambda item: (item[0][1], item[0])):
        keys = set(counts) | {(-s) % chars.p for s in counts}
        differences = [counts[s]-counts[(-s) % chars.p] for s in keys]
        ordinary = sum(a != 0 for a in differences)
        odd = sum(a % 2 for a in differences)
        source = tables[i][e, t, 1]
        assert source[0] == sum(counts.values())
        if 0 < source[0] <= cap:
            bit, rank = chars.read(source, min(cap, source[0]))
            assert rank == odd and bit == counts[0] % 2
            checked += 1
            if ordinary > odd and (cancellation is None or ordinary-odd > cancellation[-1]):
                cancellation = (e, t, masks[i], source[0], ordinary, odd, bit, ordinary-odd)
        if failed is None and odd > 2:
            bogus, small_rank = chars.read(source, 1)
            if bogus != counts[0] % 2:
                failed = (e, t, masks[i], odd//2, small_rank, bogus, counts[0] % 2)
    assert failed
    print(f"Reference: {len(minima)} minima; {checked} marked bins checked through cap {bound}")
    if cancellation:
        e, t, mask, pop, ordinary, odd, bit, _ = cancellation
        print(f"Cancellation: e={e} score={t} mask={mask} population={pop}, "
              f"integer jumps={ordinary}, binary atoms=rank={odd}, origin bit={bit}")
    e, t, mask, pairs, rank, bogus, true = failed
    print(f"Undersized cap: e={e} score={t} mask={mask}, actual pairs={pairs}, "
          f"K=1 rank={rank}, unguarded bit={bogus}, true bit={true}")
    return cancellation


def replay(p, omega, modulus, prime_divisors):
    n, cap = 4, 5
    field = BinaryField(modulus)
    order = field.size-1
    assert field.power(2, order) == 1
    assert all(field.power(2, order//k) != 1 for k in prime_divisors)
    # Thus X generates all nonzero polynomial residues; they form a field.
    assert next(i for i in range(1, field.degree+1) if pow(2, i, p) == 1) == field.degree
    assert pow(omega, n, p) == p-1
    chars = Characters(p, field, field.power(2, order//p), cap)
    bound = box_energy_bound(n, p)
    answer = select(n, omega, bound, chars, cap)
    energy, score, word, work, _ = answer
    print(f"n={n} p={p} omega={omega} K={cap} field degree={field.degree} "
          f"primitive representatives={chars.reps}; bound={bound}")
    print(f"First verified energy={energy}, score={score}, word={word}; {dict(work)}")
    if p == 73:
        full_mask_sweep(n, omega, bound, chars, answer)
    return reference(n, omega, bound, chars, cap, answer)


if __name__ == "__main__":
    replay(73, 10, 0x211, (7, 73))
    cancellation = replay(17, 2, 0x11D, (3, 5, 17))
    assert cancellation is not None
    print("PASS reciprocal parity, cancellation, and cap guard")
