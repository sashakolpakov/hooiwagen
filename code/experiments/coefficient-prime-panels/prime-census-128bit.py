"""Find the first prime >= 2^127 in each odd class mod 64 and solve d<=16."""
import argparse
import hashlib
import json
import platform
import runpy
import subprocess
from pathlib import Path
from time import perf_counter

import flint
from flint import fmpz_mod_poly_ctx

DIRECTORY = Path(__file__).resolve().parent
SEARCH = DIRECTORY / "prime-census.py"
CUTOFF = 16
N = 1024


def gp(lines):
    result = subprocess.run(["gp", "-f", "-q"], input="\n".join(lines)+"\n",
                            text=True, capture_output=True, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    return [json.loads(line) for line in result.stdout.splitlines()]


def choose_primes():
    # The first candidate is already in the requested class, since 64 divides 2^127.
    lines = ["print(version())"]
    for a in range(1, 64, 2):
        lines.append(f"p=2^127+{a};t=1;while(!isprime(p),p+=64;t++);print([{a},p,t])")
    version, *chosen = gp(lines)
    assert len(chosen) == 32
    for a, (actual_class, p, tested) in zip(range(1, 64, 2), chosen):
        assert a == actual_class and p == 2**127+a+64*(tested-1) and p.bit_length() == 128
    return version, chosen


def verify_original_places(row):
    p = row["p"]
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    full = x**N+1
    stride = row["lane_stride"]
    d = row["reduced_rank"]
    F = ring(row["reduced_factor"])
    assert F.is_irreducible()
    F_full = F(x**stride)
    assert full % F_full == 0 and F_full.degree() == row["residue_degree"]
    word = row["original_word"]
    assert len({i for i, c in word}) == len(word)
    assert all(0 <= i < N and c for i, c in word)
    assert sum(c*c for i, c in word) == row["squared_minimum"] > 0
    # Distinct factors are indexed by odd powers modulo 2d up to the local Frobenius.
    checked = set()
    for j in range(1, 2*d, 2):
        lifted = sum(int(c)*x**((j*k*stride) % (2*N)) for k, c in enumerate(F))
        factor = lifted.gcd(full)
        assert factor.degree() == F_full.degree()
        key = tuple(map(int, factor))
        if key in checked:
            continue
        transformed = sum(c*x**((i*j) % (2*N)) for i, c in word) % full
        assert transformed % factor == 0 and sum(c*c for c in word_centered(word, j)) == row["squared_minimum"]
        checked.add(key)
    assert len(checked) == row["prime_ideals"]
    return len(checked)


def word_centered(word, j):
    """Integer coefficients after the signed permutation X -> X^j."""
    values = {}
    for i, c in word:
        target = (i*j) % (2*N)
        assert target % N not in values
        values[target % N] = c if target < N else -c
    return values.values()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    implementation = runpy.run_path(str(SEARCH))
    start = perf_counter()
    gp_version, chosen = choose_primes()
    prime_seconds = perf_counter()-start
    rows = []
    for a, p, tested in chosen:
        d = min(N, ((p-1)&(1-p))//2 if p % 4 == 1 else ((p+1)&(-1-p)))
        f = implementation["order_at_two_power"](p, 2*d)
        parent_degree = implementation["order_at_two_power"](p, 2*N)
        assert f in (1, 2) and parent_degree == (N//d)*f
        if d <= CUTOFF:
            row = implementation["solve_prime"](p, CUTOFF, 0)
            assert row["status"] == "certified"
        else:
            row = {"p": p, "reduced_rank": d, "lane_stride": N//d, "residue_degree": parent_degree,
                   "prime_ideals": N//parent_degree, "status": "unrun_rank_cutoff"}
        row.update(residue_mod_64=a, candidate_primes_tested=tested)
        rows.append(row)
    search_seconds = perf_counter()-start
    completed = [r for r in rows if r["status"] == "certified"]
    checked = sum(verify_original_places(r) for r in completed)
    result = {"rank": N, "threshold": 2**127, "modulus": 64, "ldl_rank_cutoff": CUTOFF,
              "prime_choice": "least prime in each odd class at or above threshold, testing successive candidates with PARI isprime",
              "metric": "ordinary squared coefficient norm", "rational_classes": len(rows),
              "certified_classes": len(completed), "all_places": sum(r["prime_ideals"] for r in rows),
              "certified_places": checked, "unrun_classes": [r["residue_mod_64"] for r in rows if r not in completed],
              "primality_tests": sum(r["candidate_primes_tested"] for r in rows),
              "python": platform.python_version(), "python_flint": flint.__version__, "pari_gp": gp_version,
              "platform": [platform.system(), platform.release(), platform.machine()],
              "solver_sha256": hashlib.sha256(SEARCH.read_bytes()).hexdigest(),
              "program_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "prime_selection_wall_seconds": round(prime_seconds, 6),
              "selection_and_search_wall_seconds": round(search_seconds, 6),
              "total_including_transport_checks_wall_seconds": round(perf_counter()-start, 6), "records": rows}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()
