"""Congruence-rounded primitive certificate on the nonfree rank-one input.

--discover uses a bounded local search and numerical LP. Default replay
uses only integers/rationals and verifies a bound above one; odd primitive
energies then round to three. No shortest vector is supplied to discovery.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json

from exact_svp import energy, ldl
from odd_dual_certificate import affine_energy_progression
from scalar_schur import inverse, matrix_vector, congruence


DATA = Path(__file__).with_suffix(".json")


def fixture():
    p = json.loads(Path(__file__).with_name("nonfree_class.json").read_text())
    return tuple(map(tuple, p["gram"])), tuple(map(tuple, p["action"]))


def discover(g, j):
    import numpy as np
    from scipy.optimize import linprog

    n = len(g)
    c = tuple(g[i][i] % 2 for i in range(n))
    x0 = np.array([int(z) % 2 for z in matrix_vector(inverse(g), c)], dtype=int)
    gg = np.array(g, dtype=int)
    rng = np.random.default_rng(731)
    forms = set()
    for _ in range(n*n//4):
        x = x0+2*rng.integers(-1, 2, size=n)
        gradient = gg@x
        for _ in range(32*n):
            move = np.rint(-gradient/(2*np.diag(gg))).astype(int)
            change = 4*move*gradient+4*move*move*np.diag(gg)
            k = np.argmin(change)
            if change[k] >= 0:
                break
            x[k] += 2*move[k]
            gradient += 2*move[k]*gg[:, k]
        forms.add(tuple(map(int, gg@x)))
    pool = np.array(sorted(forms), dtype=int).T
    eigenvalues, eigenvectors = np.linalg.eig(np.array(j, dtype=float))
    v = eigenvectors[:, eigenvalues.imag > 0]
    assert v.shape == (n, n//2)
    norms = np.array([(v[:, i].conj()@gg@v[:, i]).real for i in range(n//2)])
    transform = v.T/np.sqrt(norms[:, None])
    columns = np.abs(transform@pool)**2
    lp = linprog(-np.ones(pool.shape[1]), A_ub=columns,
                 b_ub=np.ones(n//2), bounds=(0, None), method="highs")
    assert lp.success
    active = np.flatnonzero(lp.x > 1e-8)
    return {"denominator": 1000, "pool_size": pool.shape[1],
            "numerical_discovery_bound": float(-lp.fun),
            "terms": [{"numerator": int(np.floor(990*lp.x[i])),
                       "form": pool[:, i].tolist()} for i in active
                      if np.floor(990*lp.x[i]) > 0]}


def verify(g, j, certificate):
    n = len(g)
    assert n == 32 and congruence(g, j) == g
    ldl(g)
    c = tuple(g[i][i] % 2 for i in range(n))
    dual = tuple(zip(*j))
    assert any(c) and all((a-b) % 2 == 0
                         for a, b in zip(matrix_vector(dual, c), c))
    d = certificate["denominator"]
    assert isinstance(d, int) and d > 0
    remainder = [[d*n*g[i][k] for k in range(n)] for i in range(n)]
    total = 0
    for term in certificate["terms"]:
        m, ell = term["numerator"], tuple(term["form"])
        assert isinstance(m, int) and m >= 0 and len(ell) == n
        total += m
        v = ell
        for _ in range(n):
            assert all(isinstance(a, int) and (a-b) % 2 == 0 for a, b in zip(v, c))
            for i in range(n):
                for k in range(n):
                    remainder[i][k] -= m*v[i]*v[k]
            v = matrix_vector(dual, v)
        assert v == tuple(-z for z in ell)
    _, pivots = ldl(remainder)
    lower = F(total, d)
    assert 1 < lower
    # Rank one gives exactly one nonzero Pi residue; c is its nonzero dual.
    candidates = [(g[i][i], i) for i in range(n) if c[i] == 1]
    upper, index = min(candidates)
    witness = tuple(int(i == index) for i in range(n))
    assert energy(g, witness) == upper == 3
    pi = tuple(tuple(int(i == k)-j[i][k] for k in range(n)) for i in range(n))
    residue, modulus = affine_energy_progression(g, pi, witness)
    assert (residue, modulus) == (1, 2)
    return {"exact_rational_lower_bound": str(lower),
            "affine_energy_residue": residue, "affine_energy_modulus": modulus,
            "certified_primitive_minimum": 3,
            "upper_witness": witness,
            "smallest_exact_LDL_pivot": str(min(pivots))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--discover", action="store_true")
    args = parser.parse_args()
    g, j = fixture()
    certificate = discover(g, j) if args.discover else json.loads(DATA.read_text())["certificate"]
    result = verify(g, j, certificate)
    output = {"all_exact_checks_passed": True, "degree": 32, "ring_rank": 1,
              "nonfree_input": True, "certificate": certificate, **result,
              "discovery_enumerates_sign_cube": False,
              "certificate_verification_uses_floating_point": False,
              "uniform_success_bound_proved": False,
              "universal_exact_svp_proved": False}
    DATA.write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_exact_checks_passed": True,
                      "nonfree_input": True,
                      "rational_lower_bound": result["exact_rational_lower_bound"],
                      "certified_primitive_minimum": 3,
                      "dual_orbits": len(certificate["terms"]),
                      "pool_size": certificate["pool_size"]}))


if __name__ == "__main__":
    main()
