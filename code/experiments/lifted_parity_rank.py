"""Reciprocal parity ranks on integer lifts of a native prime syndrome.

Run: python3 experiments/lifted_parity_rank.py (uses python-flint).
The two degree-four runs search every energy, score and possible multiple pj
until a valid word is found. The degree-128 run tests one specified score and
one mask, using the full 128-digit transfer and an independent slice check.
"""
from collections import Counter
from itertools import combinations, product
from math import isqrt, prod

from types import SimpleNamespace

from flint import fmpz, nmod_poly
from isolated_parity_readout import box_energy_bound, decode, digit_code, parity_basis, valid
from reciprocal_parity_rank import BinaryField, Characters


# Primitive binary polynomials for the three field degrees used in the replay.
POLYNOMIALS = {9: 0x211, 11: 0x805, 35: 0x800000005}


def lift_parameters(n, p, omega, bound, cap):
    assert pow(omega, n, p) == p-1 and n & (n-1) == 0 and fmpz(p).is_prime()
    degree = (p*bound+1).bit_length()
    field = BinaryField(POLYNOMIALS[degree])
    modulus = field.size-1
    assert modulus > p*bound
    factors = [(int(q), k) for q, k in fmpz(modulus).factor()]
    assert prod(q**k for q, k in factors) == modulus
    # The residue X has full order M, so every nonzero residue is a unit.
    assert field.power(2, modulus) == 1
    assert all(fmpz(q).is_prime() and field.power(2, modulus//q) != 1 for q, _ in factors)
    chars = Characters(modulus, field, 2, cap)
    weights = [(pow(omega, i, p)+p//2) % p-p//2 for i in range(n)]
    print(f"n={n} p={p} B={bound} m={degree} M={modulus}, factors={factors}, "
          f"evaluated Frobenius representatives={chars.reps}")
    return weights, chars


def suffix_score_bounds(n, energy):
    """Maximum linear score at each exact remaining energy, or None."""
    rows = [[None]*(energy+1) for _ in range(n+1)]
    rows[n][0] = 0
    for i in reversed(range(n)):
        for spent in range(energy+1):
            candidates = []
            for d in range(isqrt(spent)+1):
                tail = rows[i+1][spent-d*d]
                if tail is not None:
                    candidates.append((i+1)*d+tail)
            rows[i][spent] = max(candidates, default=None)
    return rows


def transfer(weights, bound, mask, chars, work, target_score=None, encoding_radius=None):
    n, radius = len(weights), isqrt(bound)
    encoding_radius = radius if encoding_radius is None else encoding_radius
    limits = suffix_score_bounds(n, bound) if target_score is not None else None
    table = {(0, 0, 0): [1, [1]*len(chars.reps)]}
    for i, h in enumerate(weights):
        after = {}
        for d in range(-radius, radius+1):
            mark = (mask & digit_code(i, d, n, encoding_radius)).bit_count() % 2
            phase = [chars.field.power(chars.root, k*d*h % chars.p) for k in chars.reps]
            for (e, score, par), (population, old) in table.items():
                new_e, new_t = e+d*d, score+(i+1)*d
                if new_e > bound:
                    continue
                if limits is not None:
                    tail = limits[i+1][bound-new_e]
                    if tail is None or abs(target_score-new_t) > tail:
                        continue
                key = (new_e, new_t, par ^ mark)
                if key not in after:
                    after[key] = [0, [0]*len(phase)]
                entry = after[key]
                entry[0] += population
                for j, value in enumerate(old):
                    entry[1][j] ^= chars.field.mul(value, phase[j])
                work["digit_transitions"] += 1
        table = after
        work["peak_dp_states"] = max(work["peak_dp_states"], len(table))
    work["digit_passes"] += 1
    return table


def targets(p, energy):
    # |V| <= (p//2) ||x||_1 <= (p//2)*energy.
    limit = (p//2)*energy//p
    return range(-limit, limit+1)


def shifted_source(source, target, chars, shifts):
    if target not in shifts:
        shifts[target] = [chars.field.power(chars.root, -k*target % chars.p) for k in chars.reps]
    count, values = source
    return count, [chars.field.mul(value, phase) for value, phase in zip(values, shifts[target])]


def select(n, p, omega, bound, cap, weights, chars):
    masks = parity_basis(n, isqrt(bound))
    work, shifts = Counter(), {}
    tables = [transfer(weights, bound, mask, chars, work) for mask in masks]
    work["stored_score_bins"] = sum(map(len, tables))
    empty = (0, [0]*len(chars.reps))
    for energy in range(1, bound+1):
        winners = []
        scores = {score for spent, score, _ in tables[0] if spent == energy}
        for score in sorted(scores, key=lambda t: (abs(t), t)):
            sources = [tab.get((energy, score, 1), empty) for tab in tables]
            if any(source[0] > cap for source in sources):
                work["erased_scores"] += 1
                continue
            for j in targets(p, energy):
                bits = []
                for source in sources:
                    if source[0]:
                        shifted = shifted_source(source, p*j, chars, shifts)
                        bit, _ = chars.read(shifted, source[0])
                        work["ranks"] += 1
                    else:
                        bit = 0
                    bits.append(bit)
                word = decode(bits, n, isqrt(bound))
                work["word_checks"] += 1
                if valid(word, energy, score, p, omega) and sum(a*h for a, h in zip(word, weights)) == p*j:
                    winners.append((score, j, word))
        if winners:
            work["verified_words"] = len(winners)
            return energy, *winners[0], work
    raise ValueError("No covered score and lift returned a valid word")


def xor_basis(rows):
    pivots = {}
    for row in rows:
        while row:
            lead = row.bit_length()-1
            if lead not in pivots:
                pivots[lead] = row
                break
            row ^= pivots[lead]
    return list(pivots.values())


def affine_slice(n, p, omega, bound, weights, energy, score):
    """Find target words by affine spaces alone at the selected score."""
    radius = isqrt(bound)
    width = (2*radius).bit_length()
    bits = n*width
    field = BinaryField((1 << 47) | (1 << 5) | 1)
    poly = nmod_poly([int(i in (0, 5, 47)) for i in range(48)], 2)
    assert poly.factor()[1] == [(poly, 1)]
    work, columns = Counter(), []
    for point in (2, 3):  # Deterministic X and X+1; rank is certified below.
        chars = SimpleNamespace(field=field, root=point, p=field.size-1, reps=(1, -1))
        values, total_xor = [], 0
        for i in range(bits+1):
            # Final bit is the constant 1, hence use the whole slice.
            mask = 0 if i == bits else (1 << i)
            table = transfer(weights, energy, mask, chars, work, score, radius)
            count, pair = table.get((energy, score, int(i != bits)), (0, (0, 0)))
            values.append(pair)
            total_xor |= (count % 2) << i
        population = count
        columns.append((point, values))

    records = []
    for j in targets(p, energy):
        rows = []
        for point, values in columns:
            plus = field.power(point, (-p*j) % (field.size-1))
            minus = field.power(point, (p*j) % (field.size-1))
            image = [field.mul(plus, a) ^ field.mul(minus, b) for a, b in values]
            for k in range(field.degree):
                rows.append(sum(((v >> k) & 1) << i for i, v in enumerate(image)))
        basis = xor_basis(rows)
        rank = len(basis)
        # Each row is a linear combination of XORs over nonzero reciprocal
        # pairs. One word per independent pair is necessary, so c(0)<=A-rank.
        limit = population-rank
        if not limit:
            if any(v >> bits for v in basis):
                leading_one_count = 1 << (rank-1)
            else:
                leading_one_count = (total_xor >> bits) << rank
            records.append((j, rank, leading_one_count, limit, [], 0))
            continue
        candidates = [total_xor]
        for v in basis:
            candidates += [x ^ v for x in candidates]
        with_leading_one = [x for x in candidates if x & (1 << bits)]
        hits = []
        for x in with_leading_one:
            word = tuple(sum(((x >> (b*n+i)) & 1) << b for b in range(width))-radius
                         for i in range(n))
            if valid(word, energy, score, p, omega) and sum(a*h for a, h in zip(word, weights)) == p*j:
                hits.append(word)
        records.append((j, rank, len(with_leading_one), limit, hits, len(with_leading_one)))
    print(f"  Affine readout: e={energy} score={score} A={population}, {bits}+1 bits, "
          f"two GF(2^47) points; {dict(work)}")
    for j, rank, count, limit, hits, tested in records:
        # Equality also proves that the evaluated rows span the true pair space.
        assert len(hits) == limit
        print(f"    j={j:2}: dimension={rank}, leading-one candidates={count}, "
              f"tested={tested}, certified target count={limit}, verified={hits}")
    return [word for *_, hits, _ in records for word in hits]


def small(n, p, omega):
    bound, cap = box_energy_bound(n, p), 5
    weights, chars = lift_parameters(n, p, omega, bound, cap)
    energy, score, j, word, work = select(n, p, omega, bound, cap, weights, chars)
    if p == 73:
        found = affine_slice(n, p, omega, bound, weights, energy, score)
        assert found == [word]
    # The first enumeration of coefficient words verifies global minimality.
    radius = isqrt(energy)
    reference = [x for x in product(range(-radius, radius+1), repeat=n)
                 if 0 < sum(a*a for a in x) <= energy
                 and sum(a*h for a, h in zip(x, weights)) % p == 0]
    assert min(sum(a*a for a in x) for x in reference) == energy and word in reference
    print(f"  first verified energy={energy}, score={score}, j={j}, word={word}, "
          f"{len(reference)} confirmed minima; {dict(work)}")


def large_slice():
    n, p, omega, energy, cap = 128, 4294968833, 3579871529, 6, 12
    weights, chars = lift_parameters(n, p, omega, energy, cap)
    # Select by an input-only score rule, six below its six-unit maximum.
    score = sum(range(n-5, n+1))-6
    mask = (1 << (n-7)) | (1 << (n-4))
    work, shifts = Counter(), {}
    table = transfer(weights, energy, mask, chars, work, target_score=score)
    population, evaluated = source = table[energy, score, 1]
    assert 0 < population <= cap and table[energy, score, 0][0] > 0
    measured = {}
    for j in targets(p, energy):
        shifted = shifted_source(source, j*p, chars, shifts)
        measured[j] = chars.read(shifted, population)

    # At this score, a coefficient of magnitude two gives score <=4n, and
    # any negative among six units gives score <=5n. All six are positive.
    # Even the five largest other positions force the smallest to be >= first.
    first = score - sum(range(n-4, n+1))
    lifts = []
    for positions in combinations(range(first, n+1), 6):
        if sum(positions) != score:
            continue
        support = sum(1 << (i-1) for i in positions)
        if (mask & support).bit_count() % 2:
            lifts.append(sum(weights[i-1] for i in positions))
    assert population == len(lifts)
    for k, value in zip(chars.reps, evaluated):
        exact = 0
        for v in lifts:
            exact ^= chars.field.power(chars.root, k*v % chars.p)
        assert exact == value
    for j, (bit, rank) in measured.items():
        counts = Counter((v-j*p) % chars.p for v in lifts)
        keys = set(counts) | {-s % chars.p for s in counts}
        atoms = sum((counts[s]-counts[-s % chars.p]) % 2 for s in keys)
        assert bit == lifts.count(j*p) % 2 and rank == atoms
    print(f"  restricted energy={energy}, score={score}, marked/total="
          f"{population}/{population+table[energy, score, 0][0]}, "
          f"(origin bit,rank) by j={measured}; {dict(work)}")


if __name__ == "__main__":
    small(4, 73, 10)
    small(4, 17, 2)
    large_slice()
    print("PASS two witness searches and one restricted 128-coordinate transfer")
