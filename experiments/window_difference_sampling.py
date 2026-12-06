"""Exact four-word equal-lag distribution on small native residue windows.

Run: python3 experiments/window_difference_sampling.py
Or:  python3 experiments/window_difference_sampling.py --overflow
Or:  python3 experiments/window_difference_sampling.py --join
Canonical lifts and the longest occupied cyclic window are acquired only from
the input and a supplied small ambient-ball cap.  The full native minimum is
exhausted separately afterward.  All numerical enumeration costs are printed;
there is no assertion that such a window is uniformly cheap to acquire.
The --overflow mode instead acquires only capped arc paths and chain moves;
it saves nonzero responses across source levels and prices them at increasing
OUTPUT caps.  Independent native-shell enumeration starts only after a hit.
"""
from collections import defaultdict
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import isqrt
from time import perf_counter


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm(x):
    return dot(x, x)


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y))


def ambient_ball(n, bound):
    def rec(prefix, remaining):
        if len(prefix) == n:
            yield prefix
        else:
            radius = isqrt(remaining)
            for digit in range(-radius, radius+1):
                yield from rec(prefix+(digit,), remaining-digit*digit)
    yield from rec((), bound)


def acquire_window(n, p, omega, cap):
    roots = tuple(pow(omega, i, p) for i in range(n))
    lifts, visited = {}, 0
    for word in ambient_ball(n, cap):
        visited += 1
        key = dot(roots, word) % p
        if key not in lifts or (norm(word), word) < (norm(lifts[key]), lifts[key]):
            lifts[key] = word
    starts = sorted(key for key in lifts if (key-1) % p not in lifts)
    best = None
    for start in starts or [0]:
        window = []
        while len(window) < p and (start+len(window)) % p in lifts:
            window.append(lifts[(start+len(window)) % p])
        if best is None or (-len(window), start) < (-len(best[1]), best[0]):
            best = start, tuple(window)
    start, window = best
    assert all(dot(roots, word) % p == (start+i) % p for i, word in enumerate(window))
    return roots, start, window, visited, len(lifts)


def exact_lag_law(window):
    """Lag probability is (N-|lag|)/N², not proportional to its square."""
    N, distribution, lag_law, traversed = len(window), defaultdict(Fraction), {}, 0
    conditional_mean = Fraction()
    for lag in range(1-N, N):
        differences = [subtract(window[i], window[j])
                       for i in range(N) for j in range(N) if i-j == lag]
        count = len(differences)
        lag_law[lag] = Fraction(count, N*N)
        weight = Fraction(1, N*N*count)
        for first in differences:
            for second in differences:
                distribution[subtract(first, second)] += weight
                traversed += 1
        mean = tuple(sum(d[i] for d in differences) / Fraction(count)
                     for i in range(len(window[0])))
        variance = sum(map(norm, differences)) / Fraction(count) - norm(mean)
        conditional_mean += lag_law[lag] * 2 * variance
    assert sum(distribution.values()) == sum(lag_law.values()) == 1
    assert traversed == (2*N**3+N)//3
    assert sum(norm(word)*probability for word, probability in distribution.items()) == conditional_mean
    return dict(distribution), lag_law, traversed


def audit_sampling_law(window, distribution):
    """Literal independent implementation of the stipulated experiment."""
    N, direct, first_pairs = len(window), defaultdict(Fraction), defaultdict(Fraction)
    for i in range(N):
        for j in range(N):
            choices = [(k, l) for k in range(N) for l in range(N) if k-l == i-j]
            for k, l in choices:
                weight = Fraction(1, N*N*len(choices))
                word = tuple(window[i][a]-window[j][a]-window[k][a]+window[l][a]
                             for a in range(len(window[0])))
                direct[word] += weight
                first_pairs[i, j] += weight
    assert dict(direct) == distribution
    assert all(probability == Fraction(1, N*N) for probability in first_pairs.values())


def mean_bound(window, distribution):
    N = len(window)
    mean = tuple(sum(word[i] for word in window) / Fraction(N)
                 for i in range(len(window[0])))
    variance = sum(map(norm, window)) / Fraction(N) - norm(mean)
    pair_mean = sum(norm(subtract(x, y)) for x in window for y in window) / Fraction(N*N)
    actual = sum(norm(word)*probability for word, probability in distribution.items())
    assert pair_mean == 2*variance and actual <= 2*pair_mean == 4*variance
    return actual, 4*variance


def independent_minimum(n, roots, p, budget):
    """Full exact shells, with no residue-window restriction or saved witness."""
    examined = 0
    for energy in range(1, budget+1):
        for word in ambient_ball(n, energy):
            if norm(word) != energy:
                continue
            examined += 1
            if dot(roots, word) % p == 0:
                return energy, examined
    return None, examined


def run(n, p, omega, cap):
    assert pow(omega, n, p) == p-1
    roots, start, window, visited, occupied = acquire_window(n, p, omega, cap)
    distribution, lag_law, traversed = exact_lag_law(window)
    budget = 8*cap  # Input-derived reporting threshold, chosen before ground truth.
    admissible = [(word, probability) for word, probability in distribution.items()
                  if any(word) and norm(word) <= budget]
    witness = min(admissible, key=lambda item: (norm(item[0]), item[0]))[0] if admissible else None
    # Independent checks begin after window/distribution/output acquisition.
    audit_sampling_law(window, distribution)
    assert all(dot(roots, word) % p == 0 for word in distribution)
    actual, bound = mean_bound(window, distribution)
    ground, reference_work = independent_minimum(n, roots, p, budget)
    energies = defaultdict(Fraction)
    for word, probability in distribution.items():
        energies[norm(word)] += probability
    success = sum(probability for _, probability in admissible)
    assert witness is not None and norm(witness) == ground
    print(f"PASS n={n}, p={p}, omega={omega}: ambient cap={cap}, "
          f"window start={start}, N={len(window)}")
    print(f"  exact energy law={dict(sorted(energies.items()))}")
    print(f"  E q(W)={actual} <= 4v={bound}; P(0<q(W)<={budget})={success}")
    print(f"  selected={witness}; independently verified minimum={ground}")
    print(f"  exact probability of minimum energy={energies[ground]}")
    print(f"  work: {visited} ambient words, {occupied} occupied residues, "
          f"{traversed} ordered quadruples, {reference_work} reference shell words")
    assert lag_law[0] == Fraction(1, len(window))


def overflow_ap_windows(x, y, energy, roots, p, run_cap, work):
    """Actual AP decoders from disjoint grade-preserving unit-slot moves."""
    if __package__:
        from .overflow_word_exchange import add, blocks, decode, negative
    else:
        from overflow_word_exchange import add, blocks, decode, negative
    moves = blocks(x, y, energy)
    residues = [dot(roots, move) % p for move in moves]
    for scale in sorted({pow(value, -1, p) for value in residues if value}):
        work["chain_scales"] += 1
        base, available = x, []
        for move, residue in zip(moves, residues):
            value = scale*residue % p
            if value > p//2:
                base, move, value = add(base, move), negative(move), p-value
            if value:
                available.append((value, move))
        chain, tail, length = [], [], 0
        for value, move in sorted(available):
            if value <= length+1:
                chain.append((value, move, length))
                length += value
            else:
                tail.append(move)
        assert chain and chain[0][0] == 1
        for translated, start_word in enumerate([base]+[add(base, move) for move in tail]):
            work["chain_intervals"] += 1
            base_key = scale*dot(roots, start_word) % p
            first_native = -base_key % p
            # A finite declared menu, not an enumeration of an enormous AP.
            starts = set(range(min(8, length+1)))
            starts.update((max(0, length-run_cap+1), first_native+1))
            for start in sorted(starts):
                if start > length:
                    continue
                before_zero = (-base_key-start) % p
                N = min(run_cap, length-start+1, before_zero)
                if N < 3:
                    work["short_runs"] += 1
                    continue
                for early in (False, True):
                    window = tuple(decode(start_word, chain, start+j, early) for j in range(N))
                    assert all(norm(word) <= energy for word in window)
                    assert all(scale*dot(roots, word) % p == (base_key+start+j) % p
                               for j, word in enumerate(window))
                    assert all(dot(roots, word) % p for word in window)
                    yield window, (scale, tuple(value for value, _, _ in chain),
                                   length, start, bool(translated), early)


def overflow_windows(n, p, omega, cap, through, scales, work,
                     run_cap=6, pair_cap=800, window_cap=3000, first_energy=1):
    """Shared bounded source of windows; no ambient-ball enumeration."""
    if __package__:
        from .overflow_word_exchange import overflow_words
        from .native_arc_certificate import learn_arcs, native_shell_dag, verify_result
    else:
        from overflow_word_exchange import overflow_words
        from native_arc_certificate import learn_arcs, native_shell_dag, verify_result
    roots = tuple(pow(omega, i, p) for i in range(n))
    for energy in range(first_energy, through+1):
        graph = native_shell_dag(n, p, omega, energy)
        work["dag_edges"] += len(graph.edges)
        for arc_scale in scales:
            result = learn_arcs(graph, p, arc_scale, cap)
            assert verify_result(graph, p, arc_scale, cap, result)
            work["arc_"+result.status] += 1
            work["arc_passes"] += result.passes
            if result.status != "overflow":
                continue  # Even an arc hit is not used as an AP seed/output.
            words, neighbors = overflow_words(graph, result)
            assert all(len(word) == n and norm(word) == energy for word in words)
            words = sorted((word for word in words if dot(roots, word) % p),
                           key=lambda word: (word not in neighbors, word))
            work["overflow_words"] += len(words)
            for x, y in combinations(words, 2):
                if work["pairs"] >= pair_cap:
                    work["pair_cap"] += 1
                    return
                work["pairs"] += 1
                for window, detail in overflow_ap_windows(x, y, energy, roots, p, run_cap, work):
                    if work["windows"] >= window_cap:
                        work["window_cap"] += 1
                        return
                    work["windows"] += 1
                    yield energy, window, arc_scale, x, y, detail


def overflow_decode(n, p, omega, cap, through, scales=(1,),
                    run_cap=6, pair_cap=800, window_cap=3000):
    """Stream source levels, retaining the cheapest response for later caps.

    A response is NEVER rejected just because it exceeds its source shell.
    Failed output caps concern this finite acquisition schedule only; they are
    not native-shell emptiness certificates.
    """
    roots, work = tuple(pow(omega, i, p) for i in range(n)), Counter()
    best, acquire = None, True
    for output_cap in range(1, through+1):
        work["output_caps"] += 1
        if best is not None and norm(best[1]) <= output_cap:
            work["output_cap"], work["reused_response"] = output_cap, 1
            return best, work
        if not acquire:
            continue
        for energy, window, arc_scale, x, y, detail in overflow_windows(
                n, p, omega, cap, output_cap, scales, work, run_cap, pair_cap,
                window_cap, first_energy=output_cap):
            law, _, count = exact_lag_law(window)
            work["quadruples"] += count
            nonzero = [word for word in law if any(word)]
            work["nonzero_responses"] += len(nonzero)
            work["formerly_rejected_above_source"] += sum(norm(word) > energy for word in nonzero)
            if nonzero:
                witness = min(nonzero, key=lambda word: (norm(word), word))
                assert dot(roots, witness) % p == 0
                candidate = energy, witness, window, law, arc_scale, x, y, detail
                if best is None or (norm(witness), witness) < (norm(best[1]), best[1]):
                    best = candidate
                    work["response_updates"] += 1
                if norm(best[1]) <= output_cap:
                    work["output_cap"] = output_cap
                    return best, work
        acquire = not (work["pair_cap"] or work["window_cap"])
    return None, work


def run_overflow():
    started = perf_counter()
    for fixture in ((8, 337, 191, 2, 6, (1,)), (8, 97, 8, 3, 8, (1, 2, 3))):
        n, p, omega, cap, through, scales = fixture
        if p == 97:
            assert 2**n > p and through == n  # Input-only binary collision cap.
        result, work = overflow_decode(*fixture)
        print(f"OVERFLOW n={n}, p={p}, arc cap={cap}: work={dict(work)}")
        assert result is not None, "the declared finite fixture must yield an AP response"
        energy, witness, window, law, arc_scale, x, y, detail = result
        output_cap = work["output_cap"]
        roots = tuple(pow(omega, i, p) for i in range(n))
        # Ground truth is not consulted until the first AP success has stopped search.
        audit_sampling_law(window, law)
        assert all(dot(roots, word) % p == 0 for word in law)
        assert all(dot(roots, word) % p for word in window)
        actual, bound = mean_bound(window, law)
        minimum, reference_work = independent_minimum(n, roots, p, output_cap)
        probability = sum(prob for word, prob in law.items() if 0 < norm(word) <= output_cap)
        energy_law = defaultdict(Fraction)
        for word, probability_at_word in law.items():
            energy_law[norm(word)] += probability_at_word
        print(f"  source shell={energy}, OUTPUT cap={output_cap}, arc scale={arc_scale}, pair={x}, {y}")
        print(f"  AP(scale,steps,length,start,tail,early)={detail}; N={len(window)}; no native originals")
        print(f"  scaled original residues={tuple(detail[0]*dot(roots, word) % p for word in window)}")
        print(f"  original AP words={window}")
        print(f"  exact energy law={dict(sorted(energy_law.items()))}")
        print(f"  output={witness}, energy={norm(witness)}, reference minimum={minimum}")
        print(f"  E q(W)={actual} <= {bound}; P(0<q(W)<={output_cap})={probability}; "
              f"reference words={reference_work}")
        assert norm(witness) == minimum  # A finite audited success, not a stopping certificate.
        assert norm(witness) == {337: 6, 97: 4}[p]
    print(f"  both overflow fixtures PASS in {perf_counter()-started:.3f}s")


@dataclass(frozen=True)
class DifferenceRecord:
    word: tuple
    window: tuple
    signature: tuple
    indices: tuple
    rotation: int
    grade: int
    trial: int
    single_short: bool

def canonical_difference(word, roots, omega, p, work):
    """Align by an actual signed-root isometry, never by an arbitrary scalar."""
    value, rotated, best = dot(roots, word) % p, word, None
    assert value
    for shift in range(2*len(word)):
        work["root_images"] += 1
        if best is None or value < best[0]:
            best = value, rotated, shift
        value = value*omega % p
        rotated = (-rotated[-1],)+rotated[:-1]
    assert rotated == word and norm(best[1]) == norm(word)
    assert dot(roots, best[1]) % p == best[0]
    return best


def joint_decode(scales, budget=6):
    """Require a genuinely joint hit: both source windows fail at SAME budget.

    All ordered records, including duplicates, are nevertheless built, stored
    and queried.  Weak hits are counted, not presented as a new joint success.
    """
    n, p, omega = 8, 337, 191
    roots = tuple(pow(omega, i, p) for i in range(n))
    work, buckets, seen = Counter(), defaultdict(list), set()
    best_strict, first_weak = None, None
    for grade, window, _, _, _, _ in overflow_windows(
            n, p, omega, 2, 6, scales, work, pair_cap=4000, window_cap=3000):
        law, _, count = exact_lag_law(window)
        work["single_audit_quadruples"] += count
        single_short = any(any(word) and norm(word) <= budget for word in law)
        work["single_success_windows"] += single_short
        records, N, signature = [], len(window), tuple(sorted(window))
        work["build_records"] += N*N
        work["query_records"] += N*N
        for i in range(N):
            for j in range(N):
                difference = subtract(window[i], window[j])
                if not any(difference):
                    work["zero_records"] += 1
                    continue
                key, aligned, rotation = canonical_difference(difference, roots, omega, p, work)
                record = DifferenceRecord(aligned, window, signature, (i, j), rotation,
                                          grade, work["windows"], single_short)
                work["duplicate_builds"] += (key, aligned) in seen
                seen.add((key, aligned))
                records.append((key, record))
        # Query BEFORE insertion: records always come from different trials.
        for key, new in records:
            for old in buckets[key]:
                work["bucket_records"] += 1
                if old.signature == new.signature:
                    work["same_window_skips"] += 1
                    continue
                if old.word == new.word:
                    work["zero_joins"] += 1
                    continue
                witness = subtract(new.word, old.word)
                energy = norm(witness)
                work["norm_checks"] += 1
                assert energy and dot(roots, witness) % p == 0
                if old.single_short or new.single_short:
                    if energy <= budget:
                        work["weak_hits"] += 1
                        first_weak = first_weak or (witness, old, new)
                    continue
                if best_strict is None or energy < norm(best_strict[0]):
                    best_strict = witness, old, new
                if energy <= budget:
                    return (witness, old, new), best_strict, first_weak, work, buckets
        for key, record in records:
            buckets[key].append(record)
            work["stored_records"] += 1
    return None, best_strict, first_weak, work, buckets


def audit_joint_minimum(buckets, best):
    """Independent batch check after failure, removing duplicate records."""
    unique = list({(key, record.word, record.signature)
                   for key, records in buckets.items() for record in records
                   if not record.single_short})
    minimum, checks = None, 0
    for (ka, a, wa), (kb, b, wb) in combinations(unique, 2):
        if ka == kb and wa != wb:
            checks += 1
            energy = norm(subtract(a, b))
            if energy:
                minimum = energy if minimum is None else min(minimum, energy)
    assert minimum == (None if best is None else norm(best[0]))
    return len(unique), checks


def run_join():
    started = perf_counter()
    for scales in ((1,), tuple(range(1, 17))):
        hit, best, weak, work, buckets = joint_decode(scales)
        label = "1" if len(scales) == 1 else "1..16"
        print(f"JOIN p=337, arc cap=2, output cap=6, scales={label}: work={dict(work)}")
        if hit:
            witness, old, new = hit
            assert old.signature != new.signature and not old.single_short and not new.single_short
            print(f"  genuine cross-window witness={witness}, energy={norm(witness)}; "
                  f"source grades={old.grade,new.grade}, rotations={old.rotation,new.rotation}")
            break
        unique, checks = audit_joint_minimum(buckets, best)
        print(f"  no genuine joint hit; best nonzero energy="
              f"{None if best is None else norm(best[0])}; batch audit={unique} records/{checks} comparisons")
        if weak:
            witness, old, new = weak
            flags = old.single_short, new.single_short
            assert flags == (True, True)  # The first weak hit on these two menus.
            print(f"  first weak hit={witness}, energy={norm(witness)}, source grades={old.grade,new.grade}; "
                  f"individual-success flags={flags}: BOTH windows already succeed at cap 6")
    # Reference is consulted only after all selection work has stopped.
    roots = tuple(pow(191, i, 337) for i in range(8))
    minimum, reference_work = independent_minimum(8, roots, 337, 6)
    if hit:
        assert norm(hit[0]) == minimum
    print(f"  independent native minimum={minimum}; reference words={reference_work}; "
          f"runtime {perf_counter()-started:.3f}s")


def main(overflow=False, join=False):
    if join:
        run_join()
        return
    if overflow:
        run_overflow()
        return
    started = perf_counter()
    run(4, 17, 2, 1)
    run(8, 337, 191, 2)
    # An affine window has identically zero output despite a positive mean bound.
    affine = ((0, 0), (1, 0), (2, 0))
    assert all(dot((1, 2), word) % 5 == i for i, word in enumerate(affine))
    distribution, _, _ = exact_lag_law(affine)
    audit_sampling_law(affine, distribution)
    actual, bound = mean_bound(affine, distribution)
    assert distribution == {(0, 0): Fraction(1)} and actual == 0 < bound
    print("PASS affine-window control: all output zero; mean bound gives no nonzero guarantee")
    print(f"  runtime {perf_counter()-started:.3f}s")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--overflow", action="store_true",
                       help="stream capped arc AP sources; reuse saved responses at increasing OUTPUT caps")
    modes.add_argument("--join", action="store_true",
                       help="join earlier/new window differences modulo signed-root rotations")
    args = parser.parse_args()
    main(args.overflow, args.join)
