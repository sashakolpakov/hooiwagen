"""Check the geometry and signed shell counts retained in the section fixture."""

import argparse
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path


def digest(values):
    return hashlib.sha256(json.dumps(values, separators=(",", ":")).encode()).hexdigest()


def rotate(word, exponent):
    n = len(word)
    negative, shift = divmod(exponent % (2*n), n)
    shifted = [-v for v in word[-shift:]] + word[:-shift] if shift else word
    return [-v for v in shifted] if negative else shifted


def evaluate(word, root, modulus):
    result = 0
    for coefficient in reversed(word):
        result = (root*result + coefficient) % modulus
    return result


def verify(data):
    n = data["rank"]
    m = n//4
    modulus, root = (int(data[key], 16) for key in ("modulus", "root"))
    x, y = data["anchors"]
    qx, qy = (sum(v*v for v in w) for w in (x, y))
    assert len(x) == len(y) == n and pow(root, n, modulus) == modulus - 1
    assert evaluate(x, root, modulus) == evaluate(y, root, modulus) == 0
    assert 0 < qx < qy and [qx, qy] == data["squared_grades"]
    assert list(map(digest, (x, y))) == data["anchor_sha256"]

    # A nonzero minor at this prime proves field independence before reduction.
    prime = 65537
    alpha = pow(3, (prime - 1)//(2*m), prime)
    assert pow(alpha, m, prime) == prime - 1
    directions = [rotate(w, i) for w in (x, y) for i in range(4)]
    images = [[evaluate(w[j::4], alpha, prime) for j in range(4)] for w in directions]
    planes, shells, off_line, spectra = [], [], [], []
    for i, j in combinations(range(8), 2):
        a, b = images[i], images[j]
        minors = [(a[r]*b[t] - a[t]*b[r]) % prime for r, t in combinations(range(4), 2)]
        assert any(minors)
        inv = pow(next(k for k in minors if k), -1, prime)
        planes.append([k*inv % prime for k in minors])

        mixed = i < 4 <= j
        grade = qx if i < 4 else qy
        slots = [i % 4] if mixed else [i % 4, j % 4]
        shells.append(["x" if i < 4 else "y", slots, len(slots)*2*m])
        off_line.append(2*m if mixed else 0)
        spectra.append([[grade, m], [qy, m]] if mixed else [[grade, 2*m]])

    assert len(set(map(tuple, planes))) == data["distinct_sections"] == 28
    assert digest(planes) == data["field_plane_signature_sha256"]
    assert digest([shells, off_line, spectra]) == data["first_shell_and_successive_signature_sha256"]
    orbits = {
        name: [digest(rotate(w, e)) for e in range(2*n)]
        for name, w in (("x", x), ("y", y))
    }
    assert len(set(orbits["x"] + orbits["y"])) == 4*n
    firsts = set()
    incidences = 0
    for name, slots, count in shells:
        members = [h for e, h in enumerate(orbits[name]) if e % 4 in slots]
        assert len(members) == count
        firsts.update(members)
        incidences += count

    assert len(firsts) == data["distinct_signed_firsts"] == 4*n
    assert incidences == data["signed_first_incidences"] == 20*n
    assert len(data["completed_cross_phases"]) == 4
    for run in data["completed_cross_phases"]:
        assert run["complete"] and run["off_line_minimum"] == qy
        assert run["projected_orbits"] >= 1 and run["physical_orbits"] == 1
    return n, len(firsts), incidences


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", nargs="?", type=Path, default=Path(__file__).with_name("fixture.json.gz"))
    if not __debug__:
        parser.error("Run with assertions enabled.")
    records = json.loads(gzip.decompress(parser.parse_args().fixture.read_bytes()))
    print([verify(record) for record in records])
