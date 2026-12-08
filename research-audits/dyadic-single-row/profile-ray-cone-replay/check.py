"""Post hoc exact profile-ray certificate checker. Usage: python3 -B check.py.

The default uses python-flint only and reads the four archived inputs plus
certificates.json. To rediscover certificates with SciPy/HiGHS, use
python3 -B check.py --discover > /tmp/profile-ray-certificates.json.
"""

import json
import sys
from hashlib import sha256
from math import gcd
from pathlib import Path

from flint import fmpz_mat as Matrix, fmpz_poly as Poly


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FILES = {
    "public": "no-descent-64/input.json",
    "reference": "no-descent-64/verification-only.json",
    "lll_3_4": "affine-orbit-diagnostic/all-columns64/results.json",
    "lll_99_100": "no-descent-64/lll99-baseline/worker-result.json",
}
N = 64
MODULUS = Poly([1] + [0]*(N-1) + [1])


def conjugate(w):
    return Poly([w[0]] + [-w[N-i] for i in range(1, N)])


def profile(w):
    return (w * conjugate(w)) % MODULUS


def half_turn(w):
    return Poly([w[i] * (-1)**i for i in range(N)])


def defect(w, target):
    # w/target lies in the fixed real subfield exactly when this vanishes.
    delta = (w*half_turn(target) - half_turn(w)*target) % MODULUS
    assert conjugate(delta) == delta and half_turn(delta) == -delta
    return [int(delta[j]) for j in range(1, N//2, 2)]


def source_inputs():
    blobs = {name: (ROOT/path).read_bytes() for name, path in FILES.items()}
    hashes = {FILES[name]: sha256(blob).hexdigest() for name, blob in blobs.items()}
    data = {name: json.loads(blob) for name, blob in blobs.items()}
    public = data["public"]
    ref = data["reference"]
    g = Matrix(public["G"])
    den = ref["basis_denominator"]
    basis = Matrix(ref["basis_numerator"]) * Matrix(ref["scramble"])
    assert basis.transpose() * basis == den**2 * g
    assert basis * Matrix(public["J"]) == Matrix(ref["coefficient_action"]) * basis

    u34 = Matrix(data["lll_3_4"]["ambient_gram_lll_columns"]).transpose()
    u99 = Matrix(data["lll_99_100"]["U"])
    assert abs(u34.det()) == abs(u99.det()) == 1
    assert u99.transpose()*g*u99 == Matrix(data["lll_99_100"]["reduced_gram"])

    signed = []
    targets = []
    for terms in ref["reference_polynomials"]:
        coeffs = [terms.get(str(i), 0) for i in range(N)]
        h = profile(Poly(coeffs))
        assert h[0] == 4 and h != half_turn(h)
        targets.append(h)
        for _ in range(2*N):
            signed.append(coeffs)
            coeffs = [-coeffs[-1]] + coeffs[:-1]
    assert len(set(map(tuple, signed))) == 256
    known = Matrix(ref["signed_minima_original_written_coordinates"]).transpose()
    assert basis * known == den * Matrix(signed).transpose()
    bases = {"written": basis, "LLL-3/4": basis*u34, "LLL-99/100": basis*u99}
    return hashes, bases, targets


def discover(columns):
    import numpy as np
    from scipy.optimize import linprog

    for j, column in enumerate(columns):
        if not any(column):
            return {"hit_column_zero_based": j}

    # Scale constraints only for numerical discovery. The integer arithmetic
    # below independently verifies every certificate, with the original data.
    a = np.asarray(columns, dtype=float)
    a /= np.maximum(np.max(np.abs(a), axis=1), 1)[:, None]
    solution = linprog(np.zeros(a.shape[1]), A_ub=-a, b_ub=-np.ones(len(a)),
                       bounds=(None, None), method="highs")
    if not solution.success:
        raise ArithmeticError("No strict separation witness returned for this case")
    witness = [round(float(t) * 2**32) for t in solution.x]
    content = gcd(*witness)
    return {"separating_row": [t // content for t in witness]}


def main(discover_new):
    hashes, bases, targets = source_inputs()
    if discover_new:
        cert = {"source_sha256": hashes, "cases": {}}
    else:
        cert = json.loads((HERE/"certificates.json").read_text())
        assert cert["source_sha256"] == hashes
        print("Verified the four input hashes and both signed minimum orbits of grade 4.")

    for label, basis in bases.items():
        raw = [profile(Poly(column)) for column in basis.transpose().tolist()]
        # Scaling any column by a positive number preserves this cone. Thus
        # numerator profiles, unnormalized half-turn sums, and the guide 1
        # also cover rationally normalized guides and full Galois averages.
        guides = raw + [w + half_turn(w) for w in raw] + [Poly([1])]
        for index, target in enumerate(targets, start=1):
            name = f"{label}, orbit {index}"
            columns = [defect(w, target) for w in guides]
            assert len(columns) == 129
            if discover_new:
                cert["cases"][name] = discover(columns)
            record = cert["cases"][name]
            raw_hits = [i for i, col in enumerate(columns[:N]) if not any(col)]
            average_hit = not any(map(sum, zip(*columns[:N])))
            if "hit_column_zero_based" in record:
                j = record["hit_column_zero_based"]
                assert 0 <= j < len(columns) and not any(columns[j])
                verdict = f"cone hits via column {j}"
            else:
                row = record["separating_row"]
                assert len(row) == N//4 and all(type(t) is int for t in row)
                pairings = [sum(x*y for x, y in zip(row, col)) for col in columns]
                assert min(pairings) > 0
                verdict = f"cone misses; smallest exact separating pairing {min(pairings)}"
            if not discover_new:
                print(f"{name}: raw hits {raw_hits}, arithmetic-average hit {average_hit}, {verdict}")
    if discover_new:
        print(json.dumps(cert, indent=2))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--discover"]):
        raise SystemExit(__doc__)
    main(bool(sys.argv[1:]))
