"""Verify the two occupied shells of a supplied rank-512 principal ideal."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from flint import fmpz_mat as Matrix, fmpz_poly as Polynomial
from threadpoolctl import threadpool_limits

if not __debug__:
    raise SystemExit("This verifier needs assertions enabled. Run Python without -O.")
sys.dont_write_bytecode = True
from verify import cosine_bounds, digest, field_floor, grade, official, orbit


HERE = Path(__file__).resolve().parent
INPUT_HASH = "19d52d8f7dfd33519108f26020af59fdb73d4430901798b3f018216c4881ff6d"


def rotate(word, shift):
    if not shift:
        return word
    return [-v for v in word[-shift:]] + word[:-shift]


def signed_hash(words):
    return digest(json.dumps(sorted(words), separators=(",", ":")).encode())


def triangular_form(gram, spectral_floor, scale):
    """Check a rounded factor against the exact physical Gram at every coefficient."""
    proposal = np.rint(0.999 * scale * np.linalg.cholesky(np.array(gram.tolist(), dtype=float)))
    triangle = Matrix(proposal.astype(np.int64).tolist())
    error = 999**2 * scale**2 * gram - 1000**2 * triangle * triangle.transpose()
    error_bound = max(sum(abs(int(v)) for v in row) for row in error.tolist())
    assert spectral_floor > 0 and error_bound < (1000**2 - 999**2) * scale**2 * spectral_floor
    return triangle.tolist()


def lower_ball(executable, triangle, squared_radius):
    """Pin a positive coefficient of largest magnitude in the terminal slot."""
    n = len(triangle)
    maximum = math.isqrt(squared_radius) // int(triangle[-1][-1])
    assert 1 <= maximum <= 64
    body = f"{n} {maximum} {squared_radius}\n" + "".join(
        " ".join(map(str, row[:i+1])) + "\n" for i, row in enumerate(triangle)
    )
    process = subprocess.run([executable, "180"], input=body, capture_output=True,
                             text=True, check=True, timeout=200)
    lines = process.stdout.splitlines()
    status, nodes, count = lines[-1].split()
    assert status == "complete" and int(count) == len(lines) - 1
    return int(nodes), lines[:-1]


def verify(executable):
    case = json.loads((HERE / "second-512.json").read_bytes())
    expected = json.loads((HERE / "second-512-results.json").read_bytes())
    x, order, n = case["word"], case["order"], case["rank"]
    modulus, root = int(case["P"], 16), int(case["r"], 16)
    assert n == len(x) == 512 and case["seed"] == 1 and sorted(order) == list(range(n))
    assert official(n, 1, modulus, root) == case["hnf"] == INPUT_HASH
    powers = [pow(root, j, modulus) for j in range(n)]

    def in_original(w):
        return len(w) == n and sum(a*b for a, b in zip(w, powers)) % modulus == 0

    rotations = [rotate(x, j) for j in range(n)]
    assert all(in_original(w) for w in rotations)
    ring = Polynomial([1] + [0]*(n-1) + [1])
    generator = Polynomial(x)
    determinant = abs(int(generator.resultant(ring)))
    assert abs(Matrix(rotations).det()) == determinant == modulus * int(expected["relative_principal_index"], 16)

    first = grade(x)
    second, shift, sign = min(
        (grade([a+s*b for a, b in zip(x, rotations[j])]), j, s)
        for j in range(1, n) for s in (-1, 1)
    )
    assert (first, second, shift, sign) == (case["first"], case["cap"], case["second_shift"], case["second_sign"])
    y = [a+sign*b for a, b in zip(x, rotations[shift])]
    multiplier = Polynomial([1] + [0]*(shift-1) + [sign])
    assert grade(y) == second and shift == 136 and sign == -1
    assert abs(multiplier.resultant(ring)) == 256 and abs(Polynomial(y).resultant(ring)) == 256 * determinant
    block = Polynomial([1] + [0]*7 + [-1])
    assert multiplier % block == 0 and abs(block.resultant(ring)) == 256
    # The quotient by 1-X^8 is F2[X]/((X+1)^8); its even part has dimension seven.
    subspace_counts = [
        math.prod(2**(7-i)-1 for i in range(k)) // math.prod(2**(k-i)-1 for i in range(k))
        for k in range(8)
    ]
    assert sum(subspace_counts) == expected["intermediate_additive_lattices"] == 29212

    matrix = Matrix([rotations[j] for j in order])
    gram = matrix * matrix.transpose()
    conjugate = Polynomial([x[0]] + [-v for v in reversed(x[1:])])
    spectral_floor = field_floor(generator * conjugate % ring, n, cosine_bounds(n))
    scale = 4096
    triangle = triangular_form(gram, spectral_floor, scale)
    nodes, leaves = lower_ball(executable, triangle, scale**2 * second)
    found = {}
    for leaf in leaves:
        fields = leaf.split()
        assert fields[0] == "v" and len(fields) % 2 == 1
        coeff = [0]*n
        for j, value in zip(fields[1::2], fields[2::2]):
            coeff[order[int(j)]] = int(value)
        physical = Polynomial(coeff) * generator % ring
        word = [int(physical[j]) for j in range(n)]
        squared = grade(word)
        assert in_original(word)
        if 0 < squared <= second:
            found.setdefault(squared, set()).update(orbit(word))

    assert found == {first: orbit(x), second: orbit(y)}
    for squared, words in sorted(found.items()):
        assert len(words) == expected["signed_counts"][str(squared)] == 1024
        assert all(in_original(w) and grade(w) == squared for w in words)
        assert signed_hash(words) == expected["signed_set_sha256"][str(squared)]
        print(f"Squared length {squared}: {len(words)} signed vectors")
    print(f"{nodes:,} visited nodes; index of second-shell span in the principal ideal: 256")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temp, threadpool_limits(1):
        solver = str(Path(temp) / "principal-orbits")
        kernel = HERE.parent / "physical-orbits" / "principal_orbits.cpp"
        subprocess.run(["c++", "-std=c++17", "-O3", str(kernel), "-o", solver], check=True)
        verify(solver)
