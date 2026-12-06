"""Post hoc audit of the failed nonprincipal seed-two acquisition.

Use independent parent-shell data and rational span membership only.
The wider menus below are retrospective geometric diagnostics.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

from flint import fmpq_mat, fmpz_mat

from deterministic_gram_lll import lll_basis


HERE = Path(__file__).resolve().parent
CASE = "fresh-nonfree-2"


def get_case(name):
    data = json.loads((HERE / name).read_text())
    entries = data["cases"] if isinstance(data, dict) else data
    return next(item for item in entries if item["id"] == CASE)


def column_tuple(matrix):
    return tuple(int(value) for value in matrix.entries())


def span_key(rows):
    echelon, rank = fmpq_mat(rows).rref()
    return tuple(tuple((int(echelon[i, j].numerator), int(echelon[i, j].denominator))
                       for j in range(echelon.ncols())) for i in range(rank))


def orbit(word, action):
    powers = []
    v = word
    while not powers or v != word:
        powers.append(column_tuple(v))
        v = action * v
        if len(powers) > 2 * action.nrows():
            raise ValueError("Scalar orbit exceeded degree bound")
    return powers


def relative_supports(powers, targets, n, m):
    stride = n // m
    lines = [fmpz_mat([powers[t + stride*j] for j in range(m)]) for t in range(stride)]
    frame = fmpz_mat([row for line in lines for row in line.tolist()]).transpose()
    result = frame.inv() * targets.transpose()
    if frame * result != targets.transpose():
        raise ValueError("Failed relative coordinate reconstruction")
    histogram = Counter(sum(any(result[t*m+j, k] for j in range(m))
                            for t in range(stride)) for k in range(targets.nrows()))
    return dict(sorted(histogram.items())), min(span_key(line) for line in lines)


def analyze_menu(powers, rows, n, m, frozen=None):
    stride = n // m
    descriptions = [(i, None, 0) for i in range(len(powers))]
    descriptions.extend((i, j, t) for i in range(len(powers))
                        for j in range(i, len(powers)) for t in range(stride))
    if frozen is not None:
        observed = [(c["i"], c["j"], c["t"]) for c in frozen["children"]]
        if observed != descriptions:
            raise ValueError("Unmatched frozen candidate descriptions")
    ranks = Counter()
    distinct = set()
    covering_keys = set()
    first = None
    covering = 0
    incidences = 0
    covered = set()
    for i, j, t in descriptions:
        basis = [powers[i][k * stride] for k in range(m)]
        if j is not None:
            basis.extend(powers[j][t + k * stride] for k in range(m))
        matrix = fmpz_mat(basis)
        kernel, nullity = matrix.nullspace()
        rank = n - nullity
        # An exact covector annihilating all generating rows and nonzero on
        # the target certifies exclusion from the entire rational subspace.
        if matrix * kernel != fmpz_mat(matrix.nrows(), n):
            raise ValueError("Invalid annihilator identity")
        residual = rows * kernel
        hits = [k for k in range(rows.nrows()) if not any(residual[k,l] for l in range(nullity))]
        key = span_key(matrix)
        if len(key) != rank:
            raise ValueError("Inconsistent rational rank")
        if hits:
            if matrix.rank() + kernel.rank() != n:
                raise ValueError("Incomplete annihilator on positive membership")
            if first is None:
                first = {"i": i, "j": j, "t": t, "word_index": hits[0]}
            covering += 1
            incidences += len(hits)
            covered.update(hits)
            covering_keys.add(key)
        distinct.add(key)
        ranks[rank] += 1
    return {"m": m, "anchors": len(powers), "attempts": len(descriptions),
            "distinct_subspaces": len(distinct), "rational_rank_counts": dict(sorted(ranks.items())),
            "excluded_word_subspace_pairs": rows.nrows()*len(descriptions) - incidences,
            "contained_word_subspace_pairs": incidences, "covered_shell_words": len(covered),
            "covering_attempts": covering, "distinct_covering_subspaces": len(covering_keys),
            "first_cover": first}


def audit():
    case = get_case("acquisition_inputs.json")
    selected = get_case("acquisition_selector.json")
    truth = get_case("acquisition_truth.json")
    gram, action = fmpz_mat(case["G"]), fmpz_mat(case["J"])
    n, m = selected["n"], selected["m"]
    rows = fmpz_mat(truth["minima"])
    words = {tuple(word) for word in truth["minima"]}
    reference = fmpz_mat(n, 1, min(words))
    if set(orbit(reference, action)) != words or len(words) != 2*n:
        raise ValueError("The full recorded shell should be one scalar orbit")
    for word in words:
        w = fmpz_mat(n, 1, word)
        if (w.transpose()*gram*w)[0,0] != truth["minimum"]:
            raise ValueError("Unverified parent energy")
    lll = fmpz_mat(lll_basis(case["G"]))
    reduced_gram = lll.transpose() * gram * lll
    order = sorted(range(n), key=lambda j: (int(reduced_gram[j,j]), j))
    powers = [orbit(fmpz_mat(n,1,[lll[k,j] for k in range(n)]), action) for j in order]
    count = len(selected["anchors"])
    if [p[0] for p in powers[:count]] != [tuple(a["vector"]) for a in selected["anchors"]]:
        raise ValueError("Frozen anchor disagreement")
    diagnostics = [relative_supports(p, rows, n, m) for p in powers[:count]]
    return {"case": CASE, "minimum": truth["minimum"], "first_shell_words": len(words),
            "first_shell_root_orbits": 1, "frozen_minimum_candidate": selected["stages"]["pairs"]["energy"],
            "anchor_energies": [a["energy"] for a in selected["anchors"]],
            "lll_column_order": order, "anchor_word_orbits": len({min(p) for p in powers[:count]}),
            "anchor_field_lines_up_to_rotation": len({line for _,line in diagnostics}),
            "relative_support_histograms_per_anchor": [hist for hist,_ in diagnostics],
            "slots_per_anchor_chart": n//m,
            "frozen": analyze_menu(powers[:count], rows, n, m, selected),
            "posthoc_larger_subfield": analyze_menu(powers[:count], rows, n, 2*m),
            "posthoc_all_anchors": analyze_menu(powers, rows, n, m)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(audit(), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    print(result, end="")
