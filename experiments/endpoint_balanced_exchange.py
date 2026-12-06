"""Score-only balanced second phase for endpoint_unit_exchange.py.

Run: python3 experiments/endpoint_balanced_exchange.py
The native test uses an actual exposed foreign face.  A separate compressed
repeated-block control tests the conservative sufficient inequalities; it is
not a native-input example or a worst-case coverage claim.
"""
from itertools import combinations
from random import Random
from time import perf_counter

from endpoint_unit_exchange import (
    audit_endpoint, ball, dot, endpoints, exchange, norm,
)


def score_blocks(difference, weights):
    """Minimum nonempty integer score-zero packets of signed physical units."""
    atoms = [(i, 1 if value > 0 else -1)
             for i, value in enumerate(difference) for _ in range(abs(value))]
    remaining, packets = list(range(len(atoms))), []
    W = max(map(abs, weights))
    while remaining:
        table = {(0, False): ()}
        for index in remaining:
            i, sign = atoms[index]
            for (score, _), chosen in list(table.items()):
                key, candidate = (score + weights[i] * sign, True), chosen + (index,)
                if key not in table or (len(candidate), candidate) < (
                        len(table[key]), table[key]):
                    table[key] = candidate
        chosen = table[(0, True)]
        # Independent exhaustive cardinality check on these small actual inputs.
        for size in range(1, len(chosen)):
            assert all(sum(weights[atoms[j][0]] * atoms[j][1] for j in subset)
                       for subset in combinations(remaining, size))
        assert len(chosen) <= 2 * W + 1
        packet = tuple(sum(atoms[j][1] for j in chosen if atoms[j][0] == i)
                       for i in range(len(difference)))
        assert any(packet) and dot(weights, packet) == 0
        packets.append(packet)
        remaining = [j for j in remaining if j not in chosen]
    assert tuple(sum(b[i] for b in packets) for i in range(len(difference))) == difference
    assert sum(norm(b) for b in packets) <= norm(difference)
    return packets


def balance(packets, m):
    """Conditional expectation, with an exact integer potential certificate."""
    n = len(packets[0])
    groups, assigned = [[0] * n for _ in range(m)], [0] * n
    V, used = sum(norm(b) for b in packets), 0
    previous = (m - 1) * V
    for packet in packets:
        target = min(range(m), key=lambda j: (dot(groups[j], packet), j))
        groups[target] = [a + b for a, b in zip(groups[target], packet)]
        assigned = [a + b for a, b in zip(assigned, packet)]
        used += norm(packet)
        conditional = (m * sum(norm(g) for g in groups) - norm(assigned)
                       + (m - 1) * (V - used))
        assert conditional <= previous
        previous = conditional
    assert m * sum(norm(g) for g in groups) - norm(assigned) <= (m - 1) * V
    return [tuple(g) for g in groups], V


def all_moves(groups, t):
    for subset in range(1 << t):
        yield subset, tuple(sum(groups[j][i] for j in range(t) if subset >> j & 1)
                            for i in range(len(groups[0])))


def audit_mark_polynomial(x, y, groups, degree, mark, ell):
    """The (2 degree+1)-fold Boolean difference of the mark product is zero."""
    t, values = 2 * degree + 1, []
    for subset, move in all_moves(groups, t):
        u = tuple(a + b for a, b in zip(x, move))
        v = tuple(a - b for a, b in zip(y, move))
        values.append(((-1) ** subset.bit_count(), mark(u) * mark(v) % ell))
    assert sum(sign * value for sign, value in values) % ell == 0
    if values[0][1]:
        assert any(value for _, value in values[1:])


def second_phase(x, y, B, weights, mark, degree, ell, h, p):
    difference = tuple(b - a for a, b in zip(x, y))
    assert max(norm(x), norm(y)) <= B
    assert dot(weights, x) == dot(weights, y) != 0
    assert any(difference) and dot(weights, difference) == 0
    assert dot(h, x) == dot(h, y) and dot(h, x) % p
    assert mark(x) and mark(y)
    packets = score_blocks(difference, weights)
    t, m = 2 * degree + 1, 4 * (2 * degree + 1)
    groups, V = balance(packets, m)
    audit_mark_polynomial(x, y, groups, degree, mark, ell)
    guaranteed = norm(difference) > B and (32 * t) ** 2 * t * V <= B
    candidates, counts = [], {"empty": 0, "geometry": 0, "marks": 0, "valid": 0}
    for subset, g in all_moves(groups, t):
        if not subset:
            continue
        u = tuple(a + b for a, b in zip(x, g))
        v = tuple(a - b for a, b in zip(y, g))
        geometry = any(g) and max(norm(g), norm(u), norm(v)) <= B
        if guaranteed:
            assert geometry
        if not any(g):
            counts["empty"] += 1
        elif not geometry:
            counts["geometry"] += 1
        elif not (mark(u) and mark(v)):
            counts["marks"] += 1
        else:
            counts["valid"] += 1
            assert dot(weights, g) == 0
            hg = dot(h, g)
            witness = u if hg > 0 else v if hg < 0 else g
            if hg:
                assert dot(h, witness) > dot(h, x)
            assert any(witness) and norm(witness) <= B and dot(h, witness) % p == 0
            candidates.append((witness, subset, hg))
    if guaranteed:
        assert candidates
    return candidates, packets, groups, V, guaranteed, counts


def native_control():
    n, p, root, B, ell = 4, 17, 2, 5, 5
    weights, mask, score = (1, 2, 1, 5), (1, 2, 0, 0), -3
    h, faces = endpoints(n, p, root, B, weights, mask, ell, 1)
    assert any(h[i] * weights[j] != h[j] * weights[i]
               for i in range(n) for j in range(n))
    mark = lambda z: dot(mask, z) % ell
    selected = []
    for x, y in combinations(faces[score][1], 2):
        first, _, _, _, _ = exchange(x, y, B, weights, mask, ell, h, p)
        result = second_phase(x, y, B, weights, mark, 1, ell, h, p)
        if first or result[0]:
            selected.append((x, y, first, result))
    assert selected
    both = [item for item in selected if item[2] and item[3][0]]
    assert both
    x, y, first, result = max(
        both, key=lambda item: norm(tuple(b-a for a, b in zip(item[0], item[1]))))
    assert norm(tuple(b-a for a, b in zip(x, y))) > B
    # Reference enumeration starts only after the DP selected the endpoints.
    reference = list(ball(n, B))
    audit_endpoint(faces, h, reference, B, weights, mask, ell, p)
    heights = sorted({dot(h, z) for z in reference if dot(weights, z) == score
                      and mark(z) and dot(h, z) % p})
    minimum = min(norm(z) for z in reference if any(z) and dot(h, z) % p == 0)
    assert len(heights) >= 3 and minimum == 5
    candidates, packets, groups, V, guaranteed, counts = result
    assert first and candidates
    assert min(norm(z) for z, _, _ in candidates) == minimum
    assert not guaranteed
    print(f"PASS native nondegenerate face: heights={heights}; score={score}")
    print(f"  x={x}; y={y}; pair energy={norm(tuple(b-a for a,b in zip(x,y)))}")
    print(f"  packets={packets}; first three groups={groups[:3]}; V={V}")
    print(f"  direct tests={counts}; conservative threshold={guaranteed}")
    print(f"  second-phase minimum={min(candidates, key=lambda z: norm(z[0]))[0]}")


def conditioning_controls():
    # Test the actual conditional-expectation implementation, not just its bound.
    groups, V = balance([(1, -1)] * 48, 12)
    assert groups == [(4, -4)] * 12 and V == 96
    # A compressed large repetition checks the sufficient regime without a
    # numerical-B DP or expanding hundreds of thousands of identical packets.
    for degree, R, ell in ((1, 60000, 7), (2, 300000, 7)):
        t, m, B = 2 * degree + 1, 4 * (2 * degree + 1), R * R
        x, y, difference = (0, R), (R, 0), (R, -R)
        groups, V = [(R // m, -R // m)] * m, 2 * R
        assert m * sum(norm(g) for g in groups) - norm(difference) == 0
        assert (32 * t) ** 2 * t * V <= B < norm(difference)
        mark = ((lambda z: (z[0] + z[1]) % ell) if degree == 1 else
                (lambda z: (z[0] ** 2 + z[1] + 1) % ell))
        assert mark(x) and mark(y)
        audit_mark_polynomial(x, y, groups, degree, mark, ell)
        hits = 0
        for subset, g in all_moves(groups, t):
            if subset:
                assert any(g) and norm(g) <= B
                assert norm(tuple(a+b for a,b in zip(x,g))) <= B
                assert norm(tuple(a-b for a,b in zip(y,g))) <= B
                hits += bool(mark(tuple(a+b for a,b in zip(x,g))) and
                             mark(tuple(a-b for a,b in zip(y,g))))
        assert hits
    # Check the polynomial statement at unrelated nonzero affine/quadratic marks.
    rng = Random(23)
    for degree in (1, 2):
        t = 2 * degree + 1
        for _ in range(30):
            x, y = tuple(rng.randrange(-3, 4) for _ in range(3)), tuple(
                rng.randrange(-3, 4) for _ in range(3))
            groups = [tuple(rng.randrange(-2, 3) for _ in range(3)) for _ in range(t)]
            mark = lambda z: (1 + z[0] + 2*z[1] + (z[2]**2 if degree == 2 else z[2])) % 7
            audit_mark_polynomial(x, y, groups, degree, mark, 7)
    print("PASS balanced-potential, compressed sufficient-bound and 60 Boolean-degree controls")


if __name__ == "__main__":
    started = perf_counter()
    native_control()
    conditioning_controls()
    print(f"  runtime {perf_counter()-started:.3f}s")
