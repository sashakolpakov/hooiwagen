"""Learn signed-site parity constraints from separate rounded native checks.

The pricer sees a written ordinary arm and rounded rows. It never tests a
candidate's native syndrome. Native membership is used for final verification
and in a separate exhaustive audit.
"""

from math import isqrt
from random import Random


def centered(x, p):
    return (x + p // 2) % p - p // 2


def grade_words(n, grade, pinned):
    """The selected arm has positive first digit and zero last digit."""
    def descend(prefix, left):
        i = len(prefix)
        if i == n:
            if left == 0:
                yield prefix
            return
        for digit in range(-isqrt(left), isqrt(left) + 1):
            if pinned and ((i == 0 and digit <= 0) or (i == n - 1 and digit != 0)):
                continue
            yield from descend(prefix + (digit,), left - digit * digit)
    return list(descend((), grade))


def encode(word):
    n = len(word)
    result = 0
    for i, x in enumerate(word):
        for k in range(abs(x).bit_length()):
            if (abs(x) >> k) & 1:
                result |= 1 << (2*n*k + n*(x < 0) + i)
    return result


def decode(record, n, layers):
    word = []
    for i in range(n):
        pos = sum(((record >> (2*n*k+i)) & 1) << k for k in range(layers))
        neg = sum(((record >> (2*n*k+n+i)) & 1) << k for k in range(layers))
        if pos and neg:
            return None
        word.append(pos-neg)
    return tuple(word)


def reduce_pair(basis, value, witness=0):
    for bit in sorted(basis, reverse=True):
        if (value >> bit) & 1:
            row, adjustment = basis[bit]
            value ^= row
            witness ^= adjustment
    return value, witness


def insert(basis, value, witness=0):
    value, witness = reduce_pair(basis, value, witness)
    if value:
        basis[value.bit_length()-1] = (value, witness)
    return value, witness


def signature(mask, differences):
    return sum(((mask & row).bit_count() & 1) << i for i, row in enumerate(differences))


def caches(words, weights, p, q, grade):
    records = list(map(encode, words))
    passing = []
    for t in Random(p).sample(range(1, p), 2*p.bit_length()):
        row = [(2*q*centered(t*w, p)+p)//(2*p) for w in weights]
        passing.append({i for i, word in enumerate(words)
                        if 2*abs(centered(sum(a*b for a, b in zip(row, word)), q)) <= grade})
        if len(passing) < 4:
            continue
        eligible = sorted(set.intersection(*passing[-4:]))
        if not eligible:
            raise ValueError("this cache already proves the chosen arm empty")
        first = records[eligible[0]]
        differences = {}
        for j in eligible[1:]:
            insert(differences, records[j] ^ first)
        yield (first, [v for v, _ in differences.values()], len(eligible)), set(eligible)


def preimage_classes(known, n, layers):
    """Representatives of y^(-1)W / W, y=1+cyclic shift on each layer."""
    length = 2*n
    block = (1 << length)-1
    parity_images = {}
    lifts = [block << (k*length) for k in range(layers)]
    for row, _ in known.values():
        parity = sum((((row >> (k*length)) & block).bit_count() & 1) << k
                     for k in range(layers))
        residue, even = insert(parity_images, parity, row)
        if residue:
            continue
        # For even w, the cumulative bit parities solve v+shift(v)=w.
        inverse = 0
        for k in range(layers):
            bit = 0
            for i in range(length):
                position = k*length+i
                bit ^= (even >> position) & 1
                inverse |= bit << position
            assert bit == 0
        lifts.append(inverse)
    quotient = {}
    for candidate in lifts:
        insert(quotient, reduce_pair(known, candidate)[0])
    assert len(quotient) <= layers
    choices = [0]
    for v, _ in quotient.values():
        choices += [z ^ v for z in choices]
    return choices[1:]


def learn(menus, n, layers):
    known = {}
    coset_queries = cache_tests = lifted = 0
    used = set()
    while True:
        prepared = []
        for first, differences, _ in menus:
            images = {}
            for row, _ in known.values():
                insert(images, signature(row, differences), row)
            prepared.append((first, differences, images))
        found = False
        for candidate in preimage_classes(known, n, layers):
            coset_queries += 1
            for i, (first, differences, images) in enumerate(prepared):
                cache_tests += 1
                missing, correction = reduce_pair(images, signature(candidate, differences))
                if missing:
                    continue
                mask = candidate ^ correction
                assert signature(mask, differences) == 0
                rhs = (mask & first).bit_count() & 1
                assert insert(known, mask, rhs)[0]
                lifted += int(correction != 0)
                used.add(i)
                found = True
                break
            if found:
                break
        if not found:
            return known, coset_queries, cache_tests, lifted, len(used)


def solutions(rows, length):
    free = [i for i in range(length) if i not in rows]
    for choice in range(1 << len(free)):
        x = sum(((choice >> j) & 1) << i for j, i in enumerate(free))
        for pivot in sorted(rows):
            row, rhs = rows[pivot]
            x |= (((row & x).bit_count() ^ rhs) & 1) << pivot
        yield x


def main():
    n, p, omega, grade, q = 8, 881, 767, 7, 31
    assert pow(omega, n, p) == p-1
    weights = [pow(omega, i, p) for i in range(n)]
    layers = isqrt(grade).bit_length()
    length = 2*n*layers
    words = grade_words(n, grade, pinned=True)
    menus, stages = [], []
    queries = tests = 0
    for menu, surrogate_ids in caches(words, weights, p, q, grade):
        menus.append(menu)
        known, calls, attempts, lifted, used = learn(menus, n, layers)
        stages.append(len(known))
        queries += calls
        tests += attempts
        if len(menus) == 1:
            common_ids = surrogate_ids.copy()
        else:
            common_ids &= surrogate_ids
        if len(known) == length:
            break
    residual = length-len(known)
    assert residual <= 12
    hits = set()
    for record in solutions(known, length):
        word = decode(record, n, layers)
        if word is None or word[0] <= 0 or word[-1] != 0:
            continue
        if sum(x*x for x in word) != grade:
            continue
        if sum(x*w for x, w in zip(word, weights)) % p == 0:
            hits.add(word)
    audited = {v for v in words if sum(x*w for x, w in zip(v, weights)) % p == 0}
    assert hits == audited and hits
    assert all(all(((encode(v) & row).bit_count() & 1) == bit
                   for row, bit in known.values()) for v in audited)
    sizes = [s for _, _, s in menus]
    # Control: explicitly intersecting the acquired rounded tables also works
    # on this small input. The mask pricer used only their separate affine hulls.
    assert min(sizes) > 1 and {words[i] for i in common_ids} == audited
    all_counts = []
    audit_words = 0
    for energy in range(1, grade + 1):
        whole = grade_words(n, energy, pinned=False)
        all_counts.append(sum(sum(x*w for x, w in zip(v, weights)) % p == 0 for v in whole))
        audit_words += len(whole)
    assert all_counts == [0]*(grade-1) + [2*n]
    print(f"n={n} p={p} grade={grade} arm_words={len(words)} native_arm={len(audited)}")
    print(f"rounded_rows={len(menus)+3} row_word_tests={(len(menus)+3)*len(words)} "
          f"four_row_cache_sizes={sizes} direct_intersection={len(common_ids)}")
    print(f"bits={length} learned_ranks={stages} residual={residual} "
          f"coset_queries={queries} cache_tests={tests} final_nontrivial_lifts={lifted} "
          f"final_caches_used={used} checked_bit_patterns={1 << residual}")
    print("verified:", *sorted(hits))
    print(f"independent_unpinned_audit={all_counts} physical_words={audit_words}")


if __name__ == "__main__":
    main()
