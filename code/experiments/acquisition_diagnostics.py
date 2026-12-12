"""Post-run exact component grades for the frozen lower-field selector.

For a direct chart W=Fa+Fb, project C=W intersect Z^D onto each field
line along the other. Compute energies with the original Gram on the image.
These projections need not be orthogonal. A supplied set of winning words
is used only after the selector has returned.
"""

import argparse
import json
from collections import Counter
from pathlib import Path
from math import isqrt

from sympy import Matrix, Rational
from sympy.matrices.normalforms import hermite_normal_form

from dyadic_counterexample import integral_squares
from invariant_gram_recovery import flint_matrix, integral_multiple, reduced_coordinates


def field_columns(word, subfield_action, degree):
    columns = [Matrix(word)]
    for _ in range(1, degree):
        columns.append(subfield_action * columns[-1])
    return Matrix.hstack(*columns)


def grade_ball(gram, targets, node_limit):
    """Count distinct positive grades, with a certified cap on raw tree visits."""
    positive = {t for t in targets if t > 0}
    if not positive:
        return {}, {"nodes": 0, "complete": True}
    change = reduced_coordinates(gram)
    denominator, integer_gram = integral_multiple(change.T * gram * change)
    rows, scale = integral_squares([[int(x) for x in row] for row in integer_gram.tolist()])
    max_energy = max(positive)
    assert (max_energy * denominator).q == 1
    bound = int(max_energy * denominator) * scale
    nodes = 0
    energies = set()

    def visit(depth, chosen, remaining):
        nonlocal nodes
        if nodes >= node_limit:
            raise OverflowError
        nodes += 1
        if depth == len(rows):
            if remaining < bound:
                energies.add(bound - remaining)
            return
        weight, pivot, previous = rows[depth]
        offset = sum(a*b for a, b in zip(previous, chosen))
        radius = isqrt(remaining // weight)
        lo, hi = -((radius + offset) // pivot), (radius - offset) // pivot
        for digit in range(lo, hi + 1):
            cost = weight * (pivot*digit + offset)**2
            visit(depth + 1, (digit,) + chosen, remaining - cost)

    try:
        visit(0, (), bound)
    except OverflowError:
        return {}, {"nodes": nodes, "complete": False, "cap": str(max_energy)}
    order = {e: i+1 for i, e in enumerate(sorted(energies))}
    ranks = {}
    for target in positive:
        value = target * denominator * scale
        assert value.q == 1 and int(value) in order
        ranks[target] = order[int(value)]
    minimum = Rational(min(energies), denominator * scale)
    return ranks, {"complete": True, "nodes": nodes, "cap": str(max_energy),
                   "minimum": str(minimum), "positive_grade_count": len(energies)}


def analyze_chart(columns_a, columns_b, gram, words, node_limit=100000, energy=None):
    """Diagnose all supplied words in one direct chart using exact rational arithmetic."""
    chart = columns_a.row_join(columns_b)
    pivots = chart.T.rref()[1]
    if len(pivots) != chart.cols:
        return {"direct": False}
    required = list(pivots)
    coefficients = chart[required, :].inv() * words[required, :]
    reconstruction = chart * coefficients
    indices = [i for i in range(words.cols) if words[:, i] == reconstruction[:, i]]
    if not indices:
        return {"direct": True, "contained": 0}

    # Xc is integral iff c pairs integrally with every row of X. The columns
    # of H^{-T}, where H spans the row lattice, generate the full saturation.
    row_lattice = hermite_normal_form(chart.T)
    coordinates = row_lattice.inv().T
    assert all(entry.q == 1 for entry in chart * coordinates)
    cut = columns_a.cols
    sides = []
    for column_slice, frame in ((slice(None, cut), columns_a), (slice(cut, None), columns_b)):
        image = coordinates[column_slice, :]
        divisor, numerator = integral_multiple(image)
        basis = frame * hermite_normal_form(numerator) / divisor
        q = frame.T * gram * frame
        values = []
        for i in indices:
            v = coefficients[column_slice, i]
            values.append((v.T * q * v)[0])
        ranks, status = grade_ball(basis.T * gram * basis, values, node_limit)
        sides.append((values, ranks, status))

    pairs = Counter()
    energy_pairs = Counter()
    grades_by_word = []
    energies_by_word = []
    for j, i in enumerate(indices):
        if energy is not None:
            assert (words[:, i].T * gram * words[:, i])[0] == energy
        ranks = []
        costs = []
        for values, rank, _ in sides:
            value = values[j]
            ranks.append(rank.get(value, 0 if value == 0 else None))
            costs.append(str(value))
        grades_by_word.append(ranks)
        energies_by_word.append(costs)
        pairs[tuple(ranks)] += 1
        energy_pairs[tuple(costs)] += 1
    return {"direct": True, "contained": len(indices), "word_indices": indices, "grades_by_word": grades_by_word,
            "energies_by_word": energies_by_word,
            "left": sides[0][2], "right": sides[1][2],
            "component_energies": [[a,b,count] for (a,b),count in energy_pairs.items()],
            "grade_pairs": [[a,b,count] for (a,b),count in pairs.items()]}


def delayed_controls():
    """The independent published fixtures price both original marginals and their join."""
    from conductor_partner_depth import binary_product, pair_search
    results = []
    for m in (4, 8, 16):
        h = m // 2
        shear = 1
        for _ in range(m - h + 1):
            shear = binary_product(shear, 3, m)
        best, winning, grades = pair_search(m, (-1, 1), shear, 2*(2*m*m+h))
        available = sorted(g for g in grades if g <= min(winning))
        assert best == 2*(2*m*m+h) and winning == {2*m*m+h}
        assert available == list(range(2*m*m+1, 2*m*m+h+1))
        results.append({"child_field_degree": m, "parent_dimension": 4*m,
                        "parent_minimum": best, "projected_child_minimum": available[0],
                        "winning_component_energy": available[-1],
                        "first_compatible_grade": len(available)})
    return results


def subfield_orbits(words, action, m):
    """Compress the complete tied set by 2m isometric subfield rotations."""
    remaining = set(map(tuple, words))
    generators = []
    while remaining:
        first = min(remaining)
        v = Matrix(first)
        orbit = []
        for _ in range(2*m):
            orbit.append(tuple(map(int, v)))
            v = action * v
        assert len(set(orbit)) == 2*m and tuple(v) == first
        if not set(orbit) <= remaining:
            raise ValueError("Tied stage output omits a subfield rotation")
        remaining.difference_update(orbit)
        generators.append(first)
    return generators


def diagnose_case(data, case, gold, node_limit):
    truth = gold.get("minimum") if gold else None
    n, m = case["n"], case["m"]
    pair_stage = case["stages"]["pairs"]
    target = pair_stage["energy"]
    single = case["stages"]["singletons"]["energy"]
    out = {"id": case["id"], "pair_stage_best": target, "singleton_best": single,
           "certified_parent_minimum": truth,
           "represents_parent_minimum": None if truth is None else truth == target}
    strict = target is not None and single is not None and target < single
    out.update(strict_improvement=strict, chart_rule="all best direct charts on strict improvement; first best direct chart on a tie")
    if target is None:
        return {**out, "charts": []}
    gram, action = Matrix(data["G"]), Matrix(data["J"])
    stride = n // m
    subaction = action**stride
    representatives = subfield_orbits(pair_stage["vectors"], subaction, m)
    words = Matrix(representatives).T
    frames = [field_columns(a["vector"], subaction, m) for a in case["anchors"]]
    phases = [action**t for t in range(stride)]
    charts = []
    possible = [[] for _ in representatives]
    for chart_index, child in enumerate(case["children"]):
        if (child["j"] is None or child["rank"] != 2*m or child["status"] != "complete"
                or child["energy"] != target):
            continue
        a = frames[child["i"]]
        b = phases[child["t"]] * frames[child["j"]]
        result = analyze_chart(a, b, gram, words, node_limit, target)
        indices = result.pop("word_indices")
        grades_by_word = result.pop("grades_by_word")
        energies_by_word = result.pop("energies_by_word")
        chosen = Matrix(child["witness"])
        chosen_orbit = []
        for _ in range(2*m):
            chosen_orbit.append(tuple(map(int, chosen)))
            chosen = subaction * chosen
        location = indices.index(representatives.index(min(chosen_orbit)))
        result["child_witness_component_grades"] = grades_by_word[location]
        result["child_witness_component_energies"] = energies_by_word[location]
        assert 2*m*len(indices) == child["ties"]
        if gold and truth is not None and "minima" in gold:
            frame = a.row_join(b)
            pivots = list(frame.T.rref()[1])
            membership = frame * frame[pivots, :].inv()
            gold_words = Matrix(gold["minima"]).T
            gold_images = membership * gold_words[pivots, :]
            n_gold = sum(gold_images[:,k] == gold_words[:,k] for k in range(gold_words.cols))
            assert truth <= target
            assert n_gold == (child["ties"] if truth == target else 0)
            result["independent_gold_ties_in_chart"] = n_gold
        for i, grades in zip(indices, grades_by_word):
            possible[i].append(grades)
        charts.append({"trial": chart_index, "i": child["i"], "j": child["j"], "t": child["t"],
                       "subfield_orbit_size": 2*m, **result})
        if not strict:
            break

    def has_first(grades):
        return any(a is not None and b is not None and max(a, b) <= 1 for a, b in grades)

    def needs_later(grades):
        return bool(grades) and all(a is not None and b is not None for a,b in grades) and not has_first(grades)

    counts = {
        "any_direct_chart": sum(bool(x) for x in possible),
        "first_shell_or_zero_route": sum(has_first(x) for x in possible),
        "mixed_first_shell_route": sum([1,1] in x for x in possible),
        "every_measured_route_requires_higher_component_grade": sum(needs_later(x) for x in possible),
        "inconclusive_due_to_censored_grading": sum(bool(x) and not has_first(x) and not needs_later(x)
                                                    for x in possible),
    }
    return {**out, "counts_by_subfield_orbit": counts,
            "subfield_orbit_size": 2*m, "charts": charts}


def mixed_gold_pairs(chart, gold, split):
    """Integer left inverse gives simultaneous coordinates and an exact span test."""
    from flint import fmpz_mat

    mat = flint_matrix(chart)
    reduced, _, rank = mat.transpose().rref()
    pivots = [next(j for j in range(mat.nrows()) if reduced[i,j]) for i in range(rank)]
    square = fmpz_mat([[mat[i,j] for j in range(rank)] for i in pivots])
    inverse, divisor = square.inv().numer_denom()
    selected = fmpz_mat([[gold[i,j] for j in range(gold.ncols())] for i in pivots])
    coords = inverse * selected
    residual = mat * coords - divisor * gold
    in_chart = []
    mixed = []
    for j in range(gold.ncols()):
        if any(residual[i,j] for i in range(residual.nrows())):
            continue
        in_chart.append(j)
        if any(coords[i,j] for i in range(split)) and any(coords[i,j] for i in range(split,rank)):
            mixed.append(j)
    return in_chart, mixed


def scan_mixed_cases(inputs, cases, truths, node_limit):
    """Diagnostic scan of winning direct charts. Each chart/word is a distinct pair."""
    from flint import fmpz_mat
    from time import perf_counter

    start = perf_counter()
    summary = []
    sample_limit = 100
    sampled = []
    all_nodes = 0
    censored = 0
    for case in cases:
        n, m, cid = case["n"], case["m"], case["id"]
        control = truths.get(cid, {})
        if "minima" not in control:
            summary.append({"id": cid, "status": "truth unavailable"})
            continue
        data = inputs[cid]
        gram, action = Matrix(data["G"]), Matrix(data["J"])
        stride = n // m
        subaction = action**stride
        frames = [field_columns(a["vector"], subaction, m) for a in case["anchors"]]
        phases = [action**t for t in range(stride)]
        gold = sorted(control["minima"])
        gold_mat = fmpz_mat(gold).transpose()
        counts = Counter(winning_direct_charts=0, with_mixed=0, mixed_chart_word_pairs=0,
                         all_chart_word_pairs=0, graded_pairs=0)
        seen_mixed = set()
        seen_pure = set()
        seen_first_mixed = set()
        for trial, child in enumerate(case["children"]):
            if (child["status"] != "complete" or child["rank"] != 2*m or child["j"] is None
                    or child["energy"] != control["minimum"]):
                continue
            counts["winning_direct_charts"] += 1
            a = frames[child["i"]]
            b = phases[child["t"]] * frames[child["j"]]
            contains, mixed = mixed_gold_pairs(a.row_join(b), gold_mat, m)
            assert len(contains) == child["ties"]
            counts["all_chart_word_pairs"] += len(contains)
            counts["mixed_chart_word_pairs"] += len(mixed)
            counts["with_mixed"] += bool(mixed)
            seen_mixed.update(mixed)
            seen_pure.update(set(contains) - set(mixed))
            batch = mixed[:sample_limit-len(sampled)]
            if not batch:
                continue
            words = Matrix([gold[h] for h in batch]).T
            priced = analyze_chart(a, b, gram, words, node_limit, control["minimum"])
            assert priced["word_indices"] == list(range(len(batch)))
            all_nodes += priced["left"]["nodes"] + priced["right"]["nodes"]
            for k,(left,right) in enumerate(priced["grades_by_word"]):
                counts["graded_pairs"] += 1
                censored += left is None or right is None
                if left == right == 1:
                    seen_first_mixed.add(batch[k])
                sampled.append({"id": cid, "trial": trial, "lexicographic_gold_index": batch[k],
                                "component_energies": priced["energies_by_word"][k],
                                "component_grades": [left,right],
                                "component_minima": [priced["left"].get("minimum"),
                                                     priced["right"].get("minimum")]})
        def closure(vectors):
            result = set()
            for vector in vectors:
                if tuple(vector) in result:
                    continue
                v = Matrix(vector)
                for _ in range(2*n):
                    result.add(tuple(map(int, v)))
                    v = action * v
            return result

        stage_closures = {stage: closure(info["vectors"]) if info["energy"] == control["minimum"]
                          else set() for stage, info in case["stages"].items()}
        baseline = stage_closures["anchors"] | stage_closures["singletons"]
        full = baseline | stage_closures["pairs"]
        pure = closure(gold[i] for i in seen_pure)
        mixed = closure(gold[i] for i in seen_mixed)
        first_mixed = closure(gold[i] for i in seen_first_mixed)
        added = full - baseline
        complete_mixed_grades = counts["graded_pairs"] == counts["mixed_chart_word_pairs"] and all(
            None not in row["component_grades"] for row in sampled if row["id"] == cid)
        orbit_summary = {"anchors": len(stage_closures["anchors"]), "singletons": len(stage_closures["singletons"]),
                         "pairs": len(stage_closures["pairs"]), "mixed_words": len(mixed),
                         "mixed_overlap_with_baseline": len(mixed & baseline),
                         "pair_words_added": len(added), "pair_addition_equals_mixed_closure": added == mixed,
                         "additional_words_attained_by_any_pure_pair": len(added & pure)}
        if complete_mixed_grades:
            orbit_summary["additional_words_requiring_higher_mixed_grade"] = len(added - pure - first_mixed)
        summary.append({"id": cid, **counts, "distinct_gold_words_with_mixed_chart": len(seen_mixed),
                        "signed_full_rotation_closure_counts": orbit_summary})
    return {"ordering": "manifest case, unique completed chart in trial order, lexicographically sorted physical gold word",
            "summary": summary, "first_mixed_pairs": sampled, "limit": sample_limit,
            "censored_grade_pairs": censored, "enumeration_nodes": all_nodes,
            "elapsed_seconds": perf_counter()-start}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--selector", type=Path)
    parser.add_argument("--truth", type=Path)
    parser.add_argument("--delayed-controls", action="store_true")
    parser.add_argument("--mixed-gold-scan", action="store_true")
    parser.add_argument("--node-limit", type=int, default=200000)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {}
    if args.delayed_controls:
        report["delayed_controls"] = delayed_controls()
    if args.selector:
        if args.inputs is None:
            parser.error("--selector needs --inputs")
        case_inputs = json.loads(args.inputs.read_text())
        case_inputs = case_inputs if isinstance(case_inputs,list) else [case_inputs]
        data = {case["id"]: case for case in case_inputs}
        truths = {r["id"]: r for r in json.loads(args.truth.read_text())} if args.truth else {}
        selector = json.loads(args.selector.read_text())
        for key in ("selector_sha256", "protocol_sha256", "manifest_sha256"):
            if key in selector:
                report[key] = selector[key]
        report["diagnostic_node_limit_per_component_ball"] = args.node_limit
        report["cases"] = [diagnose_case(data[c["id"]], c, truths.get(c["id"]), args.node_limit)
                           for c in selector["cases"]]
        if args.mixed_gold_scan:
            if not args.truth:
                parser.error("--mixed-gold-scan requires --truth")
            report["posthoc_mixed_scan"] = scan_mixed_cases(data, selector["cases"], truths, args.node_limit)
    if not report:
        parser.error("Select --delayed-controls or --selector")
    output = json.dumps(report, separators=(",", ":")) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
