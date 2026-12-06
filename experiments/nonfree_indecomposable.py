"""Exact certificate of the residual nonfree lattice's indecomposability."""
from pathlib import Path
import json

from nonfree_class import replay
from scalar_schur import energy, matrix_vector
from sunit_probe import determinant


def main():
    here = Path(__file__).parent
    verified = replay(json.loads((here/"nonfree_class_data.json").read_text()))
    assert verified["minimum"] == 3
    g, j = verified["gram"], verified["action"]
    recovered = json.loads((here/"nonfree_search.json").read_text())
    starts = (tuple(verified["norm_three_witness"]),
              tuple(recovered["vector_in_input_basis"]))
    n = len(g)
    vertices = []
    for start in starts:
        x = start
        for _ in range(n):
            assert energy(g, x) == 3
            vertices.append(x)
            x = matrix_vector(j, x)
    assert len(set(vertices)) == 2*n
    coordinate_determinant = determinant(tuple(zip(*vertices[:n])))
    assert coordinate_determinant == -37249
    paired = [matrix_vector(g, x) for x in vertices]
    seen, queue, tree = {0}, [0], []
    while queue:
        a = queue.pop(0)
        for b in range(len(vertices)):
            if b in seen:
                continue
            pairing = sum(x*y for x, y in zip(paired[a], vertices[b]))
            if pairing:
                assert abs(pairing) == 1
                seen.add(b)
                queue.append(b)
                tree.append({"from": a, "to": b, "pairing": pairing})
    assert len(seen) == 2*n and len(tree) == 2*n-1
    result = {
        "field_degree": n, "ring_rank": 1, "minimum": 3,
        "first_orbit_coordinate_determinant": coordinate_determinant,
        "orbit_starts_in_input_basis": starts,
        "vertices": len(vertices), "nonorthogonality_spanning_tree": tree,
        "exact_minimum_certificate_replayed": True,
        "indecomposable_over_Z": True,
        "nonfree_over_cyclotomic_ring": True,
        "universal_exact_svp_gap_closed": False,
        "all_checks_passed": True,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({key: result[key] for key in (
        "all_checks_passed", "vertices", "first_orbit_coordinate_determinant",
        "indecomposable_over_Z")}))


if __name__ == "__main__":
    main()
