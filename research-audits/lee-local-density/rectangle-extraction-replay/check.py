"""Exact fixed-x pricing, four-bit cube extraction, then a separate small-ball test."""

from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
import json


ROOT = Path(__file__).resolve().parent
FROZEN_INPUT = "fbedf78f2e1ddcbfcc7194a617ab89401ce5e816e3b653234c267ed0b57456b7"


def product_mod_ring(left, right):
    n = len(left)
    answer = [0] * n
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            if i + j < n:
                answer[i + j] += a * b
            else:
                answer[i + j - n] -= a * b
    return answer


def nearest_lifts(residue, twice_center, modulus):
    quotient = (twice_center - 2 * residue) // (2 * modulus)
    lower = residue + modulus * quotient
    choices = [lower, lower + modulus]
    error = min(abs(2 * value - twice_center) for value in choices)
    return [value for value in choices if abs(2 * value - twice_center) == error]


def four_times_cost(vector, twice_center):
    return sum((2 * value - c) ** 2 for value, c in zip(vector, twice_center))


def price_labels(fixture, slope):
    positions = fixture["bit_positions"]
    n = fixture["n"]
    modulus = fixture["Q"]
    center = fixture["twice_center_each_track"]
    labels = {}
    for bits in product("01", repeat=len(positions)):
        x = [0] * n
        for position, bit in zip(positions, bits):
            x[position] = int(bit)
        residues = [(v + b) % modulus for v, b in
                    zip(product_mod_ring(slope, x), fixture["syndrome"])]
        choices = [nearest_lifts(r, c, modulus) for r, c in zip(residues, center)]
        y = [values[0] for values in choices]
        energy4 = four_times_cost(x, center) + four_times_cost(y, center)
        labels["".join(bits)] = {
            "x": x, "y": y, "y_residues": residues, "all_optimal_y_coordinates": choices,
            "fixed_x_ties": prod(map(len, choices)), "four_times_squared_energy": energy4,
            "affordable": energy4 <= 4 * fixture["squared_affine_cap"],
        }
    return labels


def enable(mask, bit):
    return mask[:bit] + "1" + mask[bit + 1:]


def cube_record(labels, slope, modulus):
    def difference(plus, minus):
        vectors = [labels[key]["x"] + labels[key]["y"] for key in plus + minus]
        signs = [1] * len(plus) + [-1] * len(minus)
        delta = [sum(s * a for s, a in zip(signs, coordinate)) for coordinate in zip(*vectors)]
        n = len(slope)
        congruent = all((a - b) % modulus == 0 for a, b in
                        zip(product_mod_ring(slope, delta[:n]), delta[n:]))
        assert congruent
        return {"delta": delta, "squared_norm": sum(a * a for a in delta),
                "all_labels_affordable": all(labels[key]["affordable"] for key in plus + minus)}

    faces = []
    edges = []
    for mask in labels:
        off = [i for i, bit in enumerate(mask) if bit == "0"]
        for i in off:
            to = enable(mask, i)
            edges.append({"from": mask, "to": to, **difference([to], [mask])})
        for i, j in combinations(off, 2):
            ends = [mask, enable(mask, i), enable(mask, j), enable(enable(mask, i), j)]
            faces.append({"corners": ends, **difference([ends[0], ends[3]], ends[1:3])})
    full_cube = all(row["affordable"] for row in labels.values())
    closed = all(face["squared_norm"] == 0 for face in faces)
    origin = "0" * len(next(iter(labels)))
    witnesses = [e["delta"] for e in edges if e["from"] == origin] if full_cube and closed else []
    return {"faces": faces, "edges": edges, "full_affordable_cube": full_cube,
            "all_faces_close": closed, "extracted_words": witnesses}


def direct_shift_image(slope, x):
    power = x[:]
    answer = [0] * len(x)
    for coefficient in slope:
        for i, value in enumerate(power):
            answer[i] += coefficient * value
        power = [-power[-1], *power[:-1]]
    return answer


def homogeneous_check(fixture, slope):
    # For squared norm at most two all entries are signs or zero.
    n, modulus = fixture["n"], fixture["Q"]
    cap = fixture["squared_independent_homogeneous_test_cap"]
    assert cap == 2
    examined = 0
    words = []
    for weight in range(1, cap + 1):
        for support in combinations(range(2 * n), weight):
            for signs in product((-1, 1), repeat=weight):
                word = [0] * (2 * n)
                for index, sign in zip(support, signs):
                    word[index] = sign
                examined += 1
                image = direct_shift_image(slope, word[:n])
                if all((a - b) % modulus == 0 for a, b in zip(image, word[n:])):
                    words.append(word)
    return {"examined_nonzero_words": examined, "accepted": words}


def main():
    raw = (ROOT / "fixture.json").read_bytes()
    assert sha256(raw).hexdigest() == FROZEN_INPUT
    fixture = json.loads(raw)
    results = {"fixture_sha256": FROZEN_INPUT, "graphs": {}}
    for name, slope in fixture["graphs"].items():
        labels = price_labels(fixture, slope)
        cube = cube_record(labels, slope, fixture["Q"])
        results["graphs"][name] = {"labels": labels, **cube}

    # Both extraction results are chosen before the independent reference enumeration.
    for name, slope in fixture["graphs"].items():
        check = homogeneous_check(fixture, slope)
        graph = results["graphs"][name]
        graph["independent_homogeneous_check"] = check
        assert all(w in check["accepted"] for w in graph["extracted_words"])
        print(name, "affordable =", sum(w["affordable"] for w in graph["labels"].values()),
              "closed affordable faces =", sum(f["all_labels_affordable"] and f["squared_norm"] == 0
                                               for f in graph["faces"]),
              "affordable edges =", sum(e["all_labels_affordable"] for e in graph["edges"]),
              "extracted =", len(graph["extracted_words"]),
              "independent homogeneous words =", len(check["accepted"]), "/", check["examined_nonzero_words"])
        assert len(graph["labels"]) == 16 and len(graph["faces"]) == 24 and len(graph["edges"]) == 32
    assert len(results["graphs"]["identity"]["extracted_words"]) == 4
    assert len(results["graphs"]["identity"]["independent_homogeneous_check"]["accepted"]) == 16
    assert not results["graphs"]["perturbed"]["independent_homogeneous_check"]["accepted"]
    (ROOT / "results.json").write_text(json.dumps(results, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
