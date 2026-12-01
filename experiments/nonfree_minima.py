"""Complete offline minimum set for moment/isolation diagnostics.

Integer triangular pruning avoids floating point. This is exponential
enumeration, not a subroutine claimed available to the quantum algorithm.
"""
from pathlib import Path
from math import isqrt
import hashlib
import json

from dyadic_counterexample import integral_squares
from exact_svp import energy


def enumerate_ball(g, bound, node_limit=20000000):
    rows, scale = integral_squares(g)
    nodes, points = 0, []

    def visit(k, chosen, remaining):
        nonlocal nodes
        nodes += 1
        assert nodes <= node_limit, "Integer enumeration node budget exhausted"
        if k == len(rows):
            if any(chosen):
                assert energy(g, chosen) <= bound
                points.append(chosen)
            return
        w, pivot, previous = rows[k]
        offset = sum(a*b for a, b in zip(previous, chosen))
        radius = isqrt(remaining//w)
        lo, hi = -((radius+offset)//pivot), (radius-offset)//pivot
        for z in range(lo, hi+1):
            cost = w*(pivot*z+offset)**2
            assert cost <= remaining
            visit(k+1, (z,)+chosen, remaining-cost)

    visit(0, (), bound*scale)
    assert len(points) == len(set(points))
    return points, nodes


def main():
    source = Path(__file__).with_name("nonfree_class.json")
    p = json.loads(source.read_text())
    g = tuple(map(tuple, p["gram"]))
    points, nodes = enumerate_ball(g, 3)
    assert points and all(energy(g, v) == 3 for v in points)
    output = {"all_checks_passed": True, "field_degree": 32, "ring_rank": 1,
              "input_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "minimum": 3, "all_minima": points,
              "complete_exact_enumeration_nodes": nodes,
              "enumeration_polynomial_time_claimed": False,
              "quantum_algorithm_subroutine": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "minima": len(points), "nodes": nodes}))


if __name__ == "__main__":
    main()
