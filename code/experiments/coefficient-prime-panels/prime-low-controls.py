"""Replay both exact rank-2048 searches for the four recorded small primes."""
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
from time import perf_counter

from verify_prime_transports import verify_record


HERE = Path(__file__).resolve().parent
N = 2048
CENSUS = runpy.run_path(str(HERE / "prime-census.py"))


def run_case(case, programs):
    p, d = case["p"], case["reduced_degree"]
    assert CENSUS["is_prime"](p) and p % (2*d) == d-1
    assert CENSUS["order_at_two_power"](p, 2*N) == 2*(N//d)
    factor = CENSUS["reduced_factor"](p, d)
    assert factor == case["factor"]
    powers = CENSUS["reduced_powers"](p, d, factor)
    fixed = [1]
    for j in range(1, d//2):
        sign = 1 if j % 2 else -1
        assert (powers[j][1] + sign*powers[d-j][1]) % p == 0
        fixed.append((powers[j][0] + sign*powers[d-j][0]) % p)
    payload = {
        "direct": f"{p} {d} 12\n" + "\n".join(f"{x} {y}" for x, y in powers),
        "selective": f"{p} {d}\n" + " ".join(map(str, fixed)),
    }
    replay = {"p": p, "reduced_degree": d}
    for name, binary in programs.items():
        clock = perf_counter()
        run = subprocess.run([str(binary)], input=payload[name], text=True,
                             check=True, capture_output=True, timeout=25)
        elapsed = perf_counter() - clock
        lines = run.stdout.splitlines()
        grade, *summary = map(int, lines[0].split())
        expected = case[name]
        assert expected["status"] == "exact" and grade == expected["squared_minimum"] > 0
        if name == "direct":
            assert len(summary) % 2 == 0
            terms = list(zip(summary[::2], summary[1::2]))
        else:
            counts = ("eigen_minimum", "fixed_search_nodes", "light_keys_all_stages",
                      "partner_keys", "partner_nodes", "cached_keys")
            assert summary == [expected[key] for key in counts]
            dense = list(map(int, lines[1].split()))
            assert len(dense) == d
            terms = [(i, c) for i, c in enumerate(dense) if c]
        assert all(0 <= i < d and c != 0 for i, c in terms)
        assert len(dict(terms)) == len(terms) and sum(c*c for i, c in terms) == grade
        word = [[i*(N//d), c] for i, c in terms]
        record = dict(p=p, reduced_rank=d, reduced_factor=factor, prime_ideals=d//2,
                      squared_minimum=grade, original_word=word, status="certified")
        places = verify_record(record, N)
        assert places == expected["places"]
        if word != expected["original_sparse_word"]:
            verify_record(dict(record, original_word=expected["original_sparse_word"]), N)
        replay[name] = dict(squared_minimum=grade, verified_places=places,
                            search_seconds=elapsed)
    assert replay["direct"]["squared_minimum"] == replay["selective"]["squared_minimum"]
    return replay


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    frozen = json.loads((HERE / "prime-low-controls.json").read_text())
    assert [(case["p"], case["reduced_degree"]) for case in frozen["cases"]] == [
        (33151, 128), (34687, 128), (33023, 256), (36607, 256)]
    with tempfile.TemporaryDirectory() as tmp:
        programs = {}
        clock = perf_counter()
        for name in ("selective", "direct"):
            source = HERE / f"prime-low-{name}.cpp"
            assert hashlib.sha256(source.read_bytes()).hexdigest() == frozen["sources"][name]
            binary = Path(tmp) / name
            subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                            str(source), "-o", str(binary)], check=True)
            programs[name] = binary
        compilation = perf_counter() - clock
        cases = [run_case(case, programs) for case in frozen["cases"]]
    print(json.dumps(dict(compilation_seconds=compilation, cases=cases), indent=2))


if __name__ == "__main__":
    main()
