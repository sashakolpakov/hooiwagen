"""Exact small control for the shell residual estimate."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import hashlib
import json
from pathlib import Path


N, Q, CAP = 4, 8, 4
ONE = (1, 0, 0, 0)
PI = (1, 1, 0, 0)
CONTROLS = [(1, 0, 0, 0), (5, 0, 4, 0), (1, 4, 0, 4), (5, 4, 4, 4)]


def multiply(a, b):
    result = [0] * N
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            site = (i+j) % N
            result[site] += (1 if i+j < N else -1)*ai*bj
    return tuple(x % Q for x in result)


def rotate(x):
    return (-x[-1], *x[:-1])


def unary():
    grades = [Counter() for _ in range(CAP+1)]
    lifts = defaultdict(list)
    for x in product(range(-2, 3), repeat=N):
        grade = sum(i*i for i in x)
        if grade <= CAP:
            residue = tuple(i % Q for i in x)
            grades[grade][residue] += 1
            lifts[residue].append(x)
    return grades, lifts


def parts(grades, slope):
    matrix = [[0] * (CAP+1) for _ in grades]
    for i, table in enumerate(grades):
        for x, count in table.items():
            y = multiply(slope, x)
            for j, other in enumerate(grades):
                matrix[i][j] += count*other[y]
    return matrix


def graph_shells(slope, lifts):
    shells = [[] for _ in range(CAP+1)]
    for xval, xs in lifts.items():
        for x, y in product(xs, lifts.get(multiply(slope, xval), ())):
            grade = sum(c*c for c in x+y)
            if grade <= CAP:
                shells[grade].append((x, y))
    return shells


def unit_group(depth):
    power = ONE
    for _ in range(depth):
        power = multiply(power, PI)
    ideal = {multiply(power, z) for z in product(range(Q), repeat=N)}
    return sorted(tuple((a+b) % Q for a, b in zip(z, ONE)) for z in ideal)


def root_orbits(shell):
    remaining = set(shell)
    sizes = []
    while remaining:
        x, y = next(iter(remaining))
        orbit = set()
        for _ in range(2*N):
            orbit.add((x, y))
            x, y = rotate(x), rotate(y)
        assert orbit <= remaining
        remaining -= orbit
        sizes.append(len(orbit))
    return sorted(sizes)


def check_depth(depth, grades):
    group = unit_group(depth)
    assert len(group) == 2**(12-depth)
    assert all(slope in group for slope in CONTROLS)
    sums = [[0] * (CAP+1) for _ in grades]
    for slope in group:
        gram = parts(grades, slope)
        for i, j in product(range(CAP+1), repeat=2):
            sums[i][j] += gram[i][j]
    mean = [[Fraction(s, len(group)) for s in row] for row in sums]
    identity = parts(grades, ONE)
    residual = [[identity[i][j]-mean[i][j] for j in range(CAP+1)]
                for i in range(CAP+1)]
    assert all(not residual[i][j] for i, j in product(range(CAP+1), repeat=2)
               if i != j)
    assert not residual[0][0]
    assert not mean[1][3] and not mean[3][1]
    shell_means = [sum(mean[j][b-j] for j in range(b+1)) for b in range(CAP+1)]
    diagonal = [residual[i][i] for i in range(CAP+1)]
    radicand = diagonal[1]*diagonal[3]
    if depth == 4:
        assert shell_means[2] == Fraction(1, 16)
    if depth == 10:
        assert shell_means == [1, 0, 2, 0, 16]
        assert (diagonal[1], diagonal[2], radicand) == (6, 8, 144)
    return dict(depth=depth, subgroup_order=len(group),
                shell_means=list(map(str, shell_means)),
                residual_diagonal=list(map(str, diagonal)),
                grade2_bound=str(diagonal[1]), grade4_refined_bound=str(diagonal[2]),
                grade4_unrefined_bound=dict(constant=str(diagonal[2]),
                                            twice_square_root=str(radicand)))


def main():
    grades, lifts = unary()
    controls = []
    for slope in CONTROLS:
        shells = graph_shells(slope, lifts)
        occupied = next(i for i, shell in enumerate(shells) if i and shell)
        controls.append(dict(slope=slope, counts=list(map(len, shells)),
                             minimum=occupied, minimum_orbit_sizes=root_orbits(shells[occupied])))
    assert [v["counts"][2] for v in controls] == [8, 0, 0, 0]
    assert [v["counts"][4] for v in controls] == [24, 8, 8, 24]
    folder = Path(__file__).parent
    hashes = {p:hashlib.sha256((folder/p).read_bytes()).hexdigest()
              for p in ("PROTOCOL.md", "check.py")}
    result = dict(sha256=hashes, unary_box_candidates=5**N,
                  unary_shells=[sum(g.values()) for g in grades],
                  controls=controls, depths=[check_depth(d, grades) for d in (4, 10)])
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
