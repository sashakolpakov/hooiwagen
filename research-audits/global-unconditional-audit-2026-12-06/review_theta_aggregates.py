"""Independent arithmetic review; never rewrites the frozen experiments."""
from fractions import Fraction
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import time

HERE = Path(__file__).resolve().parent


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, HERE / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    start = time.monotonic()
    moments = load("review_moments", "unitary-neighbor-moments/check.py")
    windows = load("review_windows", "unitary-neighbor-windows/check.py")
    rng = random.Random(20261206)
    floor_checks = 0
    for _ in range(1000):
        length = rng.randrange(100)
        slope = rng.randrange(-300, 301)
        offset = rng.randrange(-500, 501)
        modulus = rng.randrange(1, 101)
        a = rng.randrange(5)
        b = rng.randrange(5-a)
        direct = sum(t**a * ((slope*t+offset)//modulus)**b
                     for t in range(length))
        assert moments.floor_moment(length, slope, offset, modulus, a, b) == direct
        floor_checks += 1

    # Direct complete-residue moments, independent of the Euclidean algorithm.
    small = []
    for n, p, root in ((2, 5, 2), (4, 41, 3), (8, 97, 8), (32, 193, 94)):
        assert pow(root, n, p) == p-1
        energies = []
        for t in range(1, p):
            a = [((t*pow(root, j, p)+(p-1)//2) % p)-(p-1)//2
                 for j in range(n)]
            energies.append(Fraction(sum(v*v for v in a), p*p))
        result = moments.baseline_moments(n, p, root)
        mean = sum(energies)/len(energies)
        second = sum(x*x for x in energies)/len(energies)
        assert result["mean"] == moments.rational_json(mean)
        assert result["second"] == moments.rational_json(second)
        small.append({"n": n, "p": p, "complete_residues": len(energies)})

    n, p, root = 128, 4294968833, 3579871529
    large = moments.baseline_moments(n, p, root)
    archived = json.loads((HERE / "unitary-neighbor-moments/results.json").read_text())["cases"][-1]
    for key in ("mean", "second", "variance", "floor_sum_states"):
        assert large[key] == archived[key], key
    def rational(key):
        return Fraction(large[key]["numerator"], large[key]["denominator"])
    mean, variance = rational("mean"), rational("variance")
    orbit_count = (p-1)//(2*n)
    bad_bound = orbit_count*variance/(variance+(16-mean)**2)
    good_lower_bound = orbit_count-bad_bound.numerator//bad_bound.denominator
    assert good_lower_bound == 16368022

    # Independently derive first-moment and coordinate-event bounds.
    slopes = [((pow(n, -1, p)*pow(root, j, p)+(p-1)//2) % p)-(p-1)//2
              for j in range(n)]
    event_sum, interval_bound = sum(map(abs, slopes)), max(map(abs, slopes))+1
    assert (event_sum, interval_bound) == (126291913046, 2146503342)
    orbit_baseline_sum = (p*p-1)//24
    raw_distinct_lower_bound = orbit_count-orbit_baseline_sum//(15*p+1)
    assert raw_distinct_lower_bound == 4846754
    rank_select_checks = 0
    for slope in slopes:
        for k in (1, abs(slope)//2+1, abs(slope)):
            t = windows.select(slope, p, k)
            h = (p-1)//2
            sign = 1 if slope > 0 else -1
            rank = sign*((slope*t+h)//p)
            preceding = sign*((slope*(t-1)+h)//p)
            assert (rank, preceding) == (k, k-1)
            rank_select_checks += 1

    paths = ("unitary-neighbor-moments/check.py", "unitary-neighbor-moments/results.json",
             "unitary-neighbor-windows/check.py", "unitary-neighbor-windows/results.json")
    result = {"status": "PASS", "signed_floor_sum_checks": floor_checks,
              "complete_residue_moment_controls": small,
              "large_field_residues_enumerated": 0,
              "large_second_moment_matches_archive": True,
              "baseline_at_most_16_orbits_lower_bound": good_lower_bound,
              "distinct_raw_cost_responses_lower_bound": raw_distinct_lower_bound,
              "coordinate_event_sum": event_sum, "fixed_floor_interval_lower_bound": interval_bound,
              "rank_select_checks": rank_select_checks,
              "source_sha256": {s: hashlib.sha256((HERE/s).read_bytes()).hexdigest() for s in paths},
              "seconds": time.monotonic()-start,
              "scope": "Arithmetic and descriptor checks only; no large-prime theta coefficients or SVP."}
    (HERE / "theta_aggregates_root_review.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
