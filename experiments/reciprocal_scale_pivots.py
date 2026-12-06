"""Exact prefix and positive-mask acquisition of native rational scale ratios.

Run: python3 experiments/reciprocal_scale_pivots.py
Standard library only.  A capped DP retains attained integer values, including
zero XOR coefficients.  Complete tiny attained-value DPs verify the candidate
identities; independent coefficient-word enumeration audits them afterwards.
This searches fixed integer-power identities (including rational ratios), not
recentering modulo p.  Neither the prefix cap nor the complete verifier is
claimed uniformly quasipolynomial.
The positive-mask method uses O(D^2) bounded-tail oracle calls per pass.  It
covers positive leading distances; parity identities are covered when their
positive top bins are odd.  Cancellation can otherwise expose further degrees.
"""

from collections import Counter, defaultdict
import argparse
import hashlib
import json
from math import gcd, isqrt
from time import perf_counter


def insert(basis, value):
    """Insert a binary row in a highest-pivot echelon basis."""
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = value
            return True
        value ^= basis[pivot]
    return False


def nullspace(rows, columns):
    basis = {}
    for row in rows:
        insert(basis, row)
    for free in range(columns):
        if free in basis:
            continue
        vector = 1 << free
        for pivot, row in sorted(basis.items()):
            if (row & vector).bit_count() & 1:
                vector ^= 1 << pivot
        assert all(not ((row & vector).bit_count() & 1) for row in basis.values())
        yield vector


def digit_feature(i, digit, n, radius):
    """Constant bit 0 is handled once, at the start of the transfer."""
    return sum((((digit + radius) >> b) & 1) << (1 + b*n + i)
               for b in range((2*radius).bit_length()))


def feature(word, radius):
    return 1 | sum(digit_feature(i, digit, len(word), radius)
                   for i, digit in enumerate(word))


def suffix_states(n, energy):
    suffix = [None]*(n+1)
    suffix[n] = {(0, 0)}
    for i in reversed(range(n)):
        suffix[i] = {(e+d*d, s+(i+1)*d)
                     for e, s in suffix[i+1]
                     for d in range(-isqrt(energy-e), isqrt(energy-e)+1)}
    return suffix


def marked_maximum(row, energy, score, p, mask, excluded, suffix, work):
    """Largest foreign |V| of a positive marked histogram, with a witness.

    At most energy native integer values and 2*len(excluded) extra values are
    forbidden.  Keeping one more attained value at EACH tail therefore suffices.
    Parity is a DP state, not a cancellation of positive counts.
    """
    radius = isqrt(energy)
    limit = energy + 1 + 2*len(excluded)
    table = {(0, 0, mask & 1): {0: (1, ())}}
    for i, weight in enumerate(row):
        after = {}
        for (spent, old_score, parity), values in table.items():
            for digit in range(-isqrt(energy-spent), isqrt(energy-spent)+1):
                new_energy, new_score = spent+digit*digit, old_score+(i+1)*digit
                if (energy-new_energy, score-new_score) not in suffix[i+1]:
                    continue
                bit = (mask & digit_feature(i, digit, len(row), radius)).bit_count() & 1
                target = after.setdefault((new_energy, new_score, parity ^ bit), {})
                for value, (count, word) in values.items():
                    at, witness = value+weight*digit, word+(digit,)
                    if at in target:
                        old_count, old_word = target[at]
                        target[at] = old_count+count, min(old_word, witness)
                    else:
                        target[at] = count, witness
                    work["transitions"] += 1
        for key, values in after.items():
            if len(values) > 2*limit:
                ordered = sorted(values)
                after[key] = {v: values[v] for v in ordered[:limit]+ordered[-limit:]}
        table = after
        work["peak_attained_records"] = max(
            work["peak_attained_records"], sum(map(len, table.values())))
    work["oracle_calls"] += 1
    choices = [(abs(v), word, v, count)
               for v, (count, word) in table.get((energy, score, 1), {}).items()
               if v % p and abs(v) not in excluded]
    if not choices:
        return None
    distance, word, value, count = min(choices, key=lambda x: (-x[0], x[1], x[2]))
    return {"distance": distance, "word": word, "value": value, "count": count}


def positive_acquisition(row, energy, score, p, dimension, suffix, passes):
    """A maximum-weight vector-space basis exposes every positive leading value."""
    excluded, records, queries, work = set(), [], [], Counter()
    for pass_index in range(passes):
        basis, steps = {}, []
        before = tuple(sorted(excluded))
        while True:
            answers = []
            for mask in nullspace(basis.values(), dimension):
                answer = marked_maximum(
                    row, energy, score, p, mask, excluded, suffix, work)
                queries.append({"pass": pass_index, "mask": mask, "answer": answer})
                if answer is not None:
                    answers.append((mask, answer))
            if not answers:
                break
            mask, answer = min(answers, key=lambda pair:
                               (-pair[1]["distance"], pair[1]["word"], pair[0]))
            assert insert(basis, feature(answer["word"], isqrt(energy)))
            steps.append({"mask": hex(mask), **answer})
        distances = sorted({step["distance"] for step in steps}, reverse=True)
        records.append({"excluded": before, "span_rank": len(basis),
                        "distances": distances, "steps": steps,
                        "tail_cap": energy+1+2*len(before)})
        excluded.update(distances)
    assert work["oracle_calls"] <= passes*dimension*(dimension+1)//2
    return {"distances": sorted(excluded, reverse=True), "passes": records,
            "queries": queries, "work": dict(work)}


def audit_positive(acquired, row, words, energy, p):
    """Check EVERY queried maximum, and the full weight filtration, by enumeration."""
    radius = isqrt(energy)
    entries = [(abs(v), word, v, feature(word, radius)) for word in words
               if (v := sum(a*b for a, b in zip(row, word))) % p]
    for query in acquired["queries"]:
        excluded = set(acquired["passes"][query["pass"]]["excluded"])
        candidates = [entry for entry in entries
                      if entry[0] not in excluded
                      and (entry[3] & query["mask"]).bit_count() & 1]
        actual = query["answer"]
        if not candidates:
            assert actual is None
            continue
        distance, word, value, _ = min(candidates, key=lambda x: (-x[0], x[1], x[2]))
        count = sum(entry[2] == value for entry in candidates)
        assert actual == {"distance": distance, "word": word, "value": value, "count": count}
    for record in acquired["passes"]:
        remaining = [entry for entry in entries if entry[0] not in record["excluded"]]
        expected, distances = {}, set()
        for distance, _, _, bits in sorted(remaining, reverse=True):
            if insert(expected, bits):
                distances.add(distance)
        assert distances == set(record["distances"])
        # At every threshold the selected witnesses span all eligible features.
        # This checks ALL masks through the dual-space characterization.
        for threshold in {entry[0] for entry in remaining}:
            whole, selected = {}, {}
            for distance, _, _, bits in remaining:
                if distance >= threshold:
                    insert(whole, bits)
            for step in record["steps"]:
                if step["distance"] >= threshold:
                    insert(selected, feature(step["word"], radius))
            assert len(whole) == len(selected)


def transfer(row, energy, score, limit, work):
    """Exact top/bottom limit attained values at every energy/score state.

    Dropping an interior predecessor cannot change a final extreme value:
    the same next digit would supply limit distinct larger AND smaller values.
    Counts and XORs at every retained extreme are consequently complete.
    """
    n, radius = len(row), isqrt(energy)
    table = {(0, 0): {0: (1, 1)}}
    for i, weight in enumerate(row):
        after = {}
        for (spent, old_score), values in table.items():
            for digit in range(-isqrt(energy-spent), isqrt(energy-spent)+1):
                key = spent + digit*digit, old_score + (i+1)*digit
                target = after.setdefault(key, {})
                local = digit_feature(i, digit, n, radius)
                for value, (count, bits) in values.items():
                    new_value = value + weight*digit
                    old_count, old_bits = target.get(new_value, (0, 0))
                    target[new_value] = (old_count + count,
                                         old_bits ^ bits ^ (local if count & 1 else 0))
                    work["transitions"] += 1
        if limit is not None:
            for key, values in after.items():
                if len(values) > 2*limit:
                    ordered = sorted(values)
                    after[key] = {v: values[v] for v in ordered[:limit] + ordered[-limit:]}
        table = after
        work["peak_attained_records"] = max(
            work["peak_attained_records"], sum(map(len, table.values())))
    result = table.get((energy, score), {})
    assert all((bits & 1) == (count & 1) for count, bits in result.values())
    return result


def reciprocal_prefix(histogram, p, limit=None):
    """Fold +/- values only where BOTH tails have been completely retained."""
    values = sorted(histogram)
    complete = limit is None or len(values) < 2*limit
    cutoff = (0 if complete else
              max(0, values[-limit], -values[limit-1]))
    folded = defaultdict(int)
    for value, (_, bits) in histogram.items():
        if value % p and abs(value) >= cutoff:
            folded[abs(value)] ^= bits
    return {d: bits for d, bits in folded.items() if bits}, cutoff, complete


def leading_pivots(coefficients):
    basis, distances = {}, []
    for distance, bits in sorted(coefficients.items(), reverse=True):
        if insert(basis, bits):
            distances.append(distance)
    return distances


def relation_basis(left, right, scale, dimension, denominator=1):
    """Every pair with F_a(X^denominator)=F_b(X^scale)."""
    rows = {denominator*d: bits for d, bits in left.items()}
    for distance, bits in right.items():
        at = scale*distance
        rows[at] = rows.get(at, 0) ^ (bits << dimension)
    mask = (1 << dimension)-1
    for vector in nullspace(rows.values(), 2*dimension):
        a, b = vector & mask, vector >> dimension
        yield a, b, a ^ b


def same_polynomial(left, right, scale, a, b, denominator=1):
    lhs = {denominator*d for d, bits in left.items() if (a & bits).bit_count() & 1}
    rhs = {scale*d for d, bits in right.items() if (b & bits).bit_count() & 1}
    return lhs == rhs


def verify_candidates(whole, candidates, dimension, gauges, total_xor, known, metadata):
    events = []
    # Prefer smaller denominators in the rational pass; integer comparisons
    # retain their original chart/scale order.
    order = ((lambda c: (c[3], c[2], c[0], c[1]))
             if candidates and len(next(iter(candidates))) == 4 else None)
    for candidate in sorted(candidates, key=order):
        i, j, scale = candidate[:3]
        denominator = candidate[3] if len(candidate) == 4 else 1
        for a, b, vector in relation_basis(whole[i], whole[j], scale, dimension, denominator):
            assert same_polynomial(whole[i], whole[j], scale, a, b, denominator)
            if insert(known, vector):
                support = sorted(d for d, bits in whole[i].items()
                                 if (a & bits).bit_count() & 1)
                other = sorted(d for d, bits in whole[j].items()
                               if (b & bits).bit_count() & 1)
                assert support and other
                events.append({**metadata, "left_gauge": gauges[i],
                               "right_gauge": gauges[j],
                               "g": scale if denominator == 1 else f"{scale}/{denominator}",
                               "numerator": scale, "denominator": denominator,
                               "a": hex(a), "b": hex(b), "row": hex(vector),
                               "left_support": support, "right_support": other,
                               "rhs": (vector & total_xor).bit_count() & 1})
    return events


def affine_readout(known, total_xor, dimension, n, energy, score, p, omega):
    """Exact label count and singleton bit, followed by original-word checks."""
    directions = list(nullspace(known.values(), dimension))
    count = 1 << len(directions)
    leading = (count//2 if any(v & 1 for v in directions) else
               count if total_xor & 1 else 0)
    result = {"labels": count, "leading_one_labels": leading,
              "verified_words": None, "unique_leading_one_encoding": None}
    if len(directions) > 12:
        return result
    candidates = [total_xor]
    for direction in directions:
        candidates += [x ^ direction for x in candidates]
    candidates = [bits for bits in candidates if bits & 1]
    assert len(candidates) == leading
    if leading == 1:
        result["unique_leading_one_encoding"] = hex(candidates[0])
    radius, width = isqrt(energy), (2*isqrt(energy)).bit_length()
    witnesses = []
    for bits in candidates:
        word = tuple(sum(((bits >> (1+b*n+i)) & 1) << b for b in range(width))-radius
                     for i in range(n))
        if (all(abs(x) <= radius for x in word) and sum(x*x for x in word) == energy
                and sum((i+1)*x for i, x in enumerate(word)) == score
                and sum(x*pow(omega, i, p) for i, x in enumerate(word)) % p == 0):
            witnesses.append(word)
    result["verified_words"] = witnesses
    return result


def shell(n, energy):
    if not n:
        if not energy:
            yield ()
        return
    for digit in range(-isqrt(energy), isqrt(energy)+1):
        for tail in shell(n-1, energy-digit*digit):
            yield (digit,) + tail


def audit(n, p, omega, energy, score, rows, full, prefixes, events, dimension):
    """Enumeration is confined to the independent tiny-fixture audit."""
    radius = isqrt(energy)
    words = [x for x in shell(n, energy)
             if sum((i+1)*v for i, v in enumerate(x)) == score]
    references = []
    for row, actual in zip(rows, full):
        reference = {}
        for word in words:
            value = sum(a*b for a, b in zip(row, word))
            count, bits = reference.get(value, (0, 0))
            reference[value] = count+1, bits ^ feature(word, radius)
        assert reference == actual
        references.append(reference)
    for limit, truncated in prefixes:
        for expected, actual in zip(references, truncated):
            values = sorted(expected)
            keep = set(values[:limit] + values[-limit:])
            assert actual == {v: expected[v] for v in keep}
            prefix, cutoff, _ = reciprocal_prefix(actual, p, limit)
            whole, _, _ = reciprocal_prefix(expected, p)
            assert prefix == {d: bits for d, bits in whole.items() if d >= cutoff}
    native = [x for x in words
              if sum(v*pow(omega, i, p) for i, v in enumerate(x)) % p == 0]
    total_xor = native_xor = 0
    for word in words:
        total_xor ^= feature(word, radius)
    for word in native:
        native_xor ^= feature(word, radius)
    assert len(native) == 1
    for event in events:
        a, b = int(event["a"], 16), int(event["b"], 16)
        vector = a ^ b
        assert vector < (1 << dimension)
        assert not ((vector & (total_xor ^ native_xor)).bit_count() & 1)
        assert event["rhs"] == ((vector & native_xor).bit_count() & 1)
    lower = sum(1 for e in range(1, energy) for x in shell(n, e)
                if sum(v*pow(omega, i, p) for i, v in enumerate(x)) % p == 0)
    assert lower == 0
    return len(words), native[0], total_xor, words


def run(n, p, omega, energy, score, max_prefix, greedy_passes=1):
    assert (n > 1 and n & (n-1) == 0 and energy > 0 and p % 2
            and all(p % d for d in range(2, isqrt(p)+1))
            and pow(omega, n, p) == p-1)
    gauges = (1, 2)
    rows = [[(k*pow(omega, i, p)+p//2) % p-p//2 for i in range(n)]
            for k in gauges]
    dimension = 1 + n*(2*isqrt(energy)).bit_length()
    suffix = suffix_states(n, energy)
    # This acquisition runs BEFORE the complete tiny verifier or enumeration.
    positive = [positive_acquisition(row, energy, score, p, dimension, suffix, greedy_passes)
                for row in rows]
    work = Counter()
    # Explicit complete bounded-prefix verifier, charged separately from the
    # capped acquisition.  It never supplies candidate scales or pivots.
    full = [transfer(row, energy, score, None, work) for row in rows]
    verifier_work = dict(work)
    whole = [reciprocal_prefix(values, p)[0] for values in full]
    total_xor = 0
    for _, bits in full[0].values():
        total_xor ^= bits
    known = {}
    for left in whole:
        for right in whole:
            for _, _, vector in relation_basis(left, right, 1, dimension):
                insert(known, vector)
    baseline = len(known)
    baseline_rows = dict(known)
    events, prefixes, progress, tested = [], [], [], set()
    work.clear()
    limit, complete = 1, False
    while limit <= max_prefix:
        truncated = [transfer(row, energy, score, limit, work) for row in rows]
        prefixes.append((limit, truncated))
        pieces = [reciprocal_prefix(values, p, limit) for values in truncated]
        pivots = [leading_pivots(piece[0]) for piece in pieces]
        candidates = {(i, j, y//z)
                      for i, left in enumerate(pivots) for j, right in enumerate(pivots)
                      for y in left for z in right if y % z == 0 and y//z > 1}
        fresh = candidates - tested
        events.extend(verify_candidates(
            whole, fresh, dimension, gauges, total_xor, known, {"prefix": limit}))
        tested.update(fresh)
        complete = all(piece[2] for piece in pieces)
        progress.append({"L": limit, "attained": list(map(len, truncated)),
                         "safe_cutoff": [piece[1] for piece in pieces],
                         "pivot_counts": list(map(len, pivots)), "complete": complete})
        if complete:
            assert pivots == [leading_pivots(values) for values in whole]
            break
        limit *= 2
    positive_candidates = {(i, j, y//z)
                           for i, left in enumerate(positive) for j, right in enumerate(positive)
                           for y in left["distances"] for z in right["distances"]
                           if y % z == 0 and y//z > 1}
    positive_rows = dict(baseline_rows)
    positive_events = verify_candidates(
        whole, positive_candidates, dimension, gauges, total_xor, positive_rows,
        {"method": "positive-mask greedy"})
    rational_candidates = {
        (i, j, y//gcd(y, z), z//gcd(y, z))
        for i, left in enumerate(positive) for j, right in enumerate(positive)
        for y in left["distances"] for z in right["distances"] if y > z}
    rational_rows = dict(positive_rows)
    rational_events = verify_candidates(
        whole, rational_candidates, dimension, gauges, total_xor, rational_rows,
        {"method": "rational positive-mask ratios"})
    population, target, _, words = audit(
        n, p, omega, energy, score, rows, full, prefixes,
        events+positive_events+rational_events, dimension)
    for acquired, row in zip(positive, rows):
        audit_positive(acquired, row, words, energy, p)
    # These are necessary equations on the native feature XOR.  In a singleton
    # slice its constant feature bit is exactly one.  This is not a test that
    # an unknown slice is singleton; every decoded word is still verified.
    integer_readout = affine_readout(
        positive_rows, total_xor, dimension, n, energy, score, p, omega)
    rational_readout = affine_readout(
        rational_rows, total_xor, dimension, n, energy, score, p, omega)
    for readout in (integer_readout, rational_readout):
        if readout["verified_words"] is not None:
            assert target in readout["verified_words"]
        if readout["unique_leading_one_encoding"] is not None:
            assert int(readout["unique_leading_one_encoding"], 16) == feature(target, isqrt(energy))
            assert readout["verified_words"] == [target]
    summaries = []
    for acquired in positive:
        trace = json.dumps(acquired["queries"], sort_keys=True).encode()
        summaries.append({"distances": acquired["distances"], "passes": acquired["passes"],
                          "work": acquired["work"], "checked_maxima": len(acquired["queries"]),
                          "oracle_trace_sha256": hashlib.sha256(trace).hexdigest()})
    return {"n": n, "p": p, "omega": omega, "energy": energy, "score": score,
            "gauges": gauges, "rows": rows, "population": population,
            "native_word": target, "native_count": 1, "feature_dimension": dimension,
            "g1_rank": baseline, "final_rank": len(known), "prefix_complete": complete,
            "candidate_labels_before": 1 << (dimension-baseline),
            "candidate_labels_after": 1 << (dimension-len(known)),
            "positive_final_rank": len(positive_rows),
            "positive_candidate_labels_after": 1 << (dimension-len(positive_rows)),
            "positive_verified_candidate_words": integer_readout["verified_words"],
            "integer_readout": integer_readout,
            "positive_candidate_scales": sorted({g for _, _, g in positive_candidates}),
            "positive_new_rows": positive_events, "positive_acquisition": summaries,
            "rational_final_rank": len(rational_rows),
            "rational_candidate_chart_ratios": len(rational_candidates),
            "rational_new_rows": rational_events, "rational_readout": rational_readout,
            "leading_pivots": [leading_pivots(values) for values in whole],
            "candidate_scales": sorted({g for _, _, g in tested}),
            "tested_chart_scale_pairs": len(tested),
            "new_rows": events, "prefix_progress": progress,
            "prefix_work": dict(work), "complete_verifier_work": verifier_work}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-prefix", type=int, default=128)
    parser.add_argument("--greedy-passes", type=int, default=1)
    args = parser.parse_args()
    if args.max_prefix < 1 or args.greedy_passes < 1:
        parser.error("prefix and pass caps must be positive")
    start = perf_counter()
    results = [run(*fixture, args.max_prefix, args.greedy_passes) for fixture in
               ((4, 73, 10, 9, -3), (8, 337, 191, 6, -7))]
    print(json.dumps({"results": results, "seconds": round(perf_counter()-start, 3)},
                     indent=2))
    print("PASS prefix/greedy acquisition, integer/rational identities, singleton readout, and minima")


if __name__ == "__main__":
    main()
