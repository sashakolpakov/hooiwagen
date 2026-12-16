"""Verify the two complete occupied shells of two principal subideals of the
official Darmstadt 256/512/0 ideal, and their scalar presentations of that ideal.
Requires NumPy, python-flint, threadpoolctl and a C++17 compiler named c++.
Run with python3 -B verify-two-shells.py from any directory.
"""
import hashlib
import json
import math
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from flint import acb, acb_poly, arb, ctx, fmpz_mat, fmpz_poly
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
DIM = 256
SCALE = 512
NODE_LIMIT = 120_000_000
HNF_SHA = "c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71"
FIXTURE_SHA = "7a97b8540cd568d2085f43a115373675df6d5699e7db8e85c7ba66ef7949865a"


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def rotations(word):
    images = []
    for _ in range(len(word)):
        images.append(word)
        word = [-word[-1], *word[:-1]]
    return images


def signed_orbit(word):
    positive = rotations(word)
    return {tuple(v) for w in positive for v in (w, [-x for x in w])}


def grade(word):
    return sum(x*x for x in word)


def check_organizer(fixture):
    modulus = int(fixture["P"], 16)
    root = int(fixture["r"], 16)
    powers = [pow(root, i, modulus) for i in range(DIM)]
    require(pow(root, DIM, modulus) == modulus-1, "incorrect evaluation root")
    raw = hashlib.sha256(b"[")
    for i in range(DIM):
        first = modulus if i == 0 else -powers[i] % modulus
        row = [first]+[int(i == j) for j in range(1, DIM)]
        raw.update(("["+" ".join(map(str, row))+"]\n").encode())
    raw.update(b"]\n256 512 0\n[1"+b" 0"*(DIM-1)+b" 1]\n")
    require(raw.hexdigest() == HNF_SHA == fixture["official"], "organizer HNF checksum differs")
    return modulus, powers


def spectrum_floor(word):
    # The other odd powers of zeta_(2n) are conjugate to these evaluations.
    ctx.prec = 192
    polynomial = acb_poly(word)
    values = []
    for k in range(1, DIM, 2):
        zeta = acb(arb(k)/DIM).exp_pi_i()
        lower = (abs(polynomial(zeta))**2).lower()
        values.append(int(lower.floor().unique_fmpz()))
    floor = min(values)
    require(floor > 0, "spectral lower bound did not separate zero")
    return floor


def triangular_bound(rows, eigenvalue_floor):
    gram = rows*rows.transpose()
    proposal = np.rint((0.995*SCALE)*np.linalg.cholesky(np.asarray(gram.tolist(), dtype=float)))
    triangle = fmpz_mat([[int(t) for t in row] for row in proposal])
    require(all(triangle[i, j] == 0 for i in range(DIM) for j in range(i+1, DIM)),
            "factor is not lower triangular")
    # For E below, ||E||_2 <= max_i sum_j |E_ij|. Thus the strict bound
    # certifies T T^t <= SCALE^2 G, independent of the floating proposal.
    error = 995**2*SCALE**2*gram - 1000**2*triangle*triangle.transpose()
    row_bound = max(sum(abs(t) for t in row) for row in error.tolist())
    require(row_bound < (1000**2-995**2)*SCALE**2*eigenvalue_floor,
            "triangle did not certify the physical metric")
    return triangle


def walk(exe, rows, floor, cap, reference_nodes):
    triangle = triangular_bound(rows, floor)
    header = f"{DIM} {cap*SCALE**2} {NODE_LIMIT}\n"
    body = "".join(" ".join(map(str, row[:i+1]))+"\n" for i,row in enumerate(triangle.tolist()))
    result = subprocess.run([str(exe)], input=header+body, text=True, capture_output=True,
                            timeout=120, check=True)
    nodes = int(result.stderr)
    require(nodes == reference_nodes, "unexpected traversal count for the saved fixture")
    coefficients = [list(map(int,line.split())) for line in result.stdout.splitlines()]
    require(coefficients and all(len(row) == DIM for row in coefficients), "malformed leaves")
    physical = fmpz_mat(coefficients)*rows
    shells = {}
    for row in physical.tolist():
        word = list(map(int, row))
        q = grade(word)
        if 0 < q <= cap:
            shells.setdefault(q, set()).update(signed_orbit(word))
    return shells, nodes


def verify_case(case, modulus, powers, exe):
    x = case["word"]
    require(len(x) == DIM and all(type(z) is int for z in x), "invalid physical generator")
    basis = rotations(x)
    require(all(sum(a*b for a,b in zip(w,powers)) % modulus == 0 for w in basis),
            "principal basis fails the original HNF")
    phi = fmpz_poly([1]+[0]*(DIM-1)+[1])
    index_in_ring = abs(fmpz_poly(x).resultant(phi))
    index = int(case["principal_relative_index"], 16)
    require(abs(fmpz_mat(basis).det()) == index_in_ring == index*modulus and index > 1,
            "principal determinant or ambient index differs")

    cap, j, sign = min((grade([a+s*b for a,b in zip(x, image)]), shift, s)
                       for shift,image in enumerate(basis[1:], 1) for s in (-1,1))
    require(grade(x) < cap == case["cap"], "two-rotation endpoint differs")
    multiplier = [1]+[0]*(j-1)+[sign]
    require(sum(multiplier)%2 == 0 and abs(fmpz_poly(multiplier).resultant(phi)) == 2,
            "second orbit does not generate the index-two parity kernel")
    second = [a+sign*b for a,b in zip(x,basis[j])]
    expected = {grade(x): signed_orbit(x), cap: signed_orbit(second)}
    for q, words in expected.items():
        require(len(words) == 2*DIM and all(grade(w) == q for w in words), "incorrect signed orbit")
        require(all(sum(a*b for a,b in zip(w,powers)) % modulus == 0 for w in words),
                "shell misses original HNF")
        packed = json.dumps(sorted(words),separators=(",",":")).encode()
        require(digest(packed) == case["signed_hashes"][str(q)], "signed shell hash differs")

    floor = spectrum_floor(x)
    orders = [range(DIM), [(31*i+17)%DIM for i in range(DIM)]]
    require(len(case["orders"]) == len(orders), "missing recorded traversal")
    counts = []
    for order, reference_nodes in zip(orders, case["orders"]):
        rows = fmpz_mat([basis[i] for i in order])
        shells, nodes = walk(exe, rows, floor, cap, reference_nodes)
        require(shells == expected, "physical search did not reproduce the two complete shells")
        counts.append(nodes)
    print(f"Generator q={grade(x)}; second q={cap}, multiplier 1+({sign})X^{j}; "
          f"512 signed words at each grade; nodes {counts}", flush=True)
    return x, fmpz_mat(basis), index


def verify_additive_generator(principal, partner):
    # The least k>0 with k*y in xR is the common reduced denominator of
    # the unique rational coordinates of y in the full rotation basis of x.
    _, basis, index = principal
    y = fmpz_mat([partner])
    rational = basis.transpose().solve(y.transpose()).transpose()
    numerator, denominator = rational.numer_denom()
    denominator = int(denominator)
    require(numerator*basis == denominator*y, "scalar return does not reconstruct the partner")
    common = denominator
    for entry in numerator.entries():
        common = math.gcd(common, int(entry))
    require(common == 1 and denominator == index, "partner fails to generate the full quotient")
    return denominator.bit_length()


def main():
    raw = (HERE/"two-shells.json").read_bytes()
    require(digest(raw) == FIXTURE_SHA, "two-shell fixture checksum differs")
    fixture = json.loads(raw)
    modulus, powers = check_organizer(fixture)
    require(len(fixture["cases"]) == 2, "both signed generators are required")
    with tempfile.TemporaryDirectory() as tmp, threadpool_limits(1):
        exe = Path(tmp)/"two-shells"
        subprocess.run(["c++", "-std=c++17", "-O3", str(HERE/"two-shells.cpp"), "-o", str(exe)],
                       check=True)
        cases = [verify_case(case, modulus, powers, exe) for case in fixture["cases"]]
        for principal, partner in ((cases[0],cases[1]), (cases[1],cases[0])):
            bits = verify_additive_generator(principal, partner[0])
            print(f"Generator q={grade(principal[0])}: partner generates the full "
                  f"additive quotient of {bits}-bit order", flush=True)


if __name__ == "__main__":
    main()
