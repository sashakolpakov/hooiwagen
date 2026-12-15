"""Run PARI's bounded ball search or NTL's one-word search on official inputs."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import subprocess
import sys
from time import monotonic

from flint import fmpz_mat

PACKAGE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACKAGE))
from cofactors import INPUT_DIGEST, original_prime

SMALL_INPUT = "c1b428171dacd7306a2ae19e99d574fc89e30707ad439eab5032e7db2c3c03ea"
HARD_BASIS = "b8275be7fff34a23a1e50f74314e938a8ab54c5a4ef275b28b310d9cea91d612"
CAP = {16: 1_711_513, 256: 33_499_932}
MAX_PAIRS = 512


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def integers(raw):
    return list(map(int, re.findall(rb"-?\d+", raw)))


def input_basis(instance, principal_word=None):
    raw = instance.read_bytes()
    input_hash = digest(raw)
    if input_hash == SMALL_INPUT:
        if principal_word is not None:
            raise ValueError("Principal-word trials use the rank-256 input")
        rows = [integers(line) for line in raw.splitlines()[:16]]
        prime, root = rows[0][0], -rows[1][0] % rows[0][0]
        basis_hash = input_hash
    elif input_hash == INPUT_DIGEST:
        prime, root = original_prime(instance)
        if principal_word is None:
            with gzip.open(PACKAGE / "hnf-bkz40.fplll.gz", "rb") as stream:
                source = stream.read()
            basis_hash = digest(source)
            if basis_hash != HARD_BASIS:
                raise ValueError("Unexpected decompressed block-40 basis")
            rows = [integers(s) for s in re.findall(rb"\[([^\[\]]+)\]", source)]
        else:
            from public_words import RECORDS
            word = json.loads(principal_word.read_text())
            word_hash = digest(json.dumps(word, separators=(",", ":")).encode())
            q = sum(x*x for x in word)
            if (q, word_hash) not in RECORDS.values() or len(word) != 256:
                raise ValueError("Unexpected submitted word")
            rows = [word]
            for _ in range(255):
                row = rows[-1]
                rows.append([-row[-1], *row[:-1]])
            basis_hash = digest(json.dumps(rows, separators=(",", ":")).encode())
    else:
        raise ValueError("Use the official rank-16 index-32 or rank-256 index-512 seed-zero file")
    n = len(rows)
    assert n == (16 if input_hash == SMALL_INPUT else 256)
    powers = [pow(root, j, prime) for j in range(n)]
    assert all(len(row) == n and sum(x*p for x, p in zip(row, powers)) % prime == 0 for row in rows)
    index, rem = divmod(abs(int(fmpz_mat(rows).det())), prime)
    assert rem == 0 and (index > 1 if principal_word is not None else index == 1)
    return rows, prime, powers, input_hash, basis_hash, index


def grade(word, prime, powers):
    assert len(word) == len(powers) and any(word)
    assert sum(x*p for x, p in zip(word, powers)) % prime == 0
    return sum(x*x for x in word)


def installed(name):
    executable = shutil.which(str(name))
    if executable is None:
        raise FileNotFoundError(f"Cannot find executable: {name}")
    return str(Path(executable).resolve())


def run_child(command, path, seconds):
    """Keep the raw stream, including every complete callback before a timeout."""
    before = os.times()
    start = monotonic()
    with (path / "stdout.txt").open("wb") as out, (path / "stderr.txt").open("wb") as err:
        group = ({"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == "nt"
                 else {"start_new_session": True})
        child = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=out, stderr=err,
                                 cwd=path, **group)
        timed_out = False
        try:
            child.wait(timeout=seconds)
        except subprocess.TimeoutExpired:
            timed_out = True
            if os.name == "nt":
                subprocess.run(["taskkill", "/PID", str(child.pid), "/T", "/F"], check=False,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                if child.poll() is None:
                    child.kill()
            else:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            child.wait()
    wall = monotonic() - start
    after = os.times()
    cpu = None if os.name == "nt" else (after.children_user - before.children_user
                                         + after.children_system - before.children_system)
    return {"returncode": child.returncode, "timed_out": timed_out,
            "process_wall_seconds": wall, "process_cpu_seconds": cpu}


def pari_script(rows, cap, stock, real_gram):
    matrix = fmpz_mat(rows)
    gram = matrix * matrix.transpose()
    text = ";".join(",".join(map(str, row)) for row in gram.tolist())
    encoding = ""
    if real_gram:
        # Both floor and ceiling must agree with the source integer. This also
        # checks negative entries, zeros, and every off-diagonal coefficient.
        encoding = (
            'Z=G; G=Z*1.0; n=matsize(Z)[1];\n'
            '{c=0; for(i=1,n,for(j=1,n,v=G[i,j]; '
            'if(floor(v)!=Z[i,j] || ceil(v)!=Z[i,j] || round(v)!=Z[i,j],quit(3)); '
            'if(v!=0,if(type(v)!="t_REAL" || bitprecision(v)<256,quit(4)); c++))); '
            'write("encoded.txt",n^2," ",c," ",default(realbitprecision));}\n'
            'default(debug,3);\n'
        )
    return (f'default(parisizemax,800000000);\ndefault(parisize,64000000);\n'
            f'default(realbitprecision,256);\nG=[{text}];\n{encoding}'
            'write("events.txt","START ",getwalltime()," ",version()," ",default(realbitprecision));\n'
            f'r=qfminim(G,{cap},{stock},2);\n'
            'if(type(r)!="t_VEC",error("qfminim failed"));\n'
            'write("events.txt","DONE ",getwalltime()," ",r[1]," ",matsize(r[3])[2]);\n'
            'for(i=1,matsize(r[3])[2],print("V ",Vec(r[3][,i])));\nquit;\n')


def complete_lines(out, terminated):
    if terminated and out and not out.endswith(b"\n"):
        # A process may be killed partway through writing its final vector.
        return out.splitlines()[:-1]
    return out.splitlines()


def read_pari(rows, prime, powers, path, out, terminated, cap, stock, principal):
    events_path = path / "events.txt"
    events = events_path.read_text().splitlines() if events_path.exists() else []
    complete = len(events) == 2 and events[-1].startswith("DONE ") and not terminated
    signed = []
    for line in complete_lines(out, terminated):
        if line.startswith(b"V "):
            coefficients = json.loads(line[2:])
            assert len(coefficients) == len(rows)
            active = [(c, row) for c, row in zip(coefficients, rows) if c]
            word = tuple(sum(c*row[j] for c, row in active) for j in range(len(rows)))
            assert grade(word, prime, powers) <= cap
            signed.extend((word, tuple(-x for x in word)))
    assert len(set(signed)) == len(signed)
    count = None
    if complete:
        _, _, reported, saved = events[-1].split()
        count = int(reported)
        assert len(signed) == 2 * int(saved) == count <= 2 * stock
        if len(rows) == 16:
            with gzip.open(PACKAGE / "shortest-vectors.json.gz", "rt") as f:
                expected = json.load(f)["instances"]["darmstadt-rank16-seed0"]["vectors"]
            assert set(signed) == set(map(tuple, expected))
    matches = None
    if principal and complete:
        expected = {tuple(row) for row in rows} | {tuple(-x for x in row) for row in rows}
        assert len(expected) == 512
        matches = set(signed) == expected
    if signed and len(rows) == 256 and not principal:
        payload = json.dumps(sorted(signed), separators=(",", ":")).encode()
        (path / "signed-vectors.json.gz").write_bytes(gzip.compress(payload, mtime=0))
    return {"solver_call_entered": bool(events), "solver_returned": complete,
            "least_returned_squared_norm": min((sum(x*x for x in w) for w in signed), default=None),
            "matches_all_512_signed_rotations": matches,
            "signed_count_reported": count, "verified_signed_vectors": len(signed),
            "storage_limit_reached": count == 2 * stock if complete else None,
            "signed_set_sha256": digest(json.dumps(sorted(signed), separators=(",", ":")).encode())
                                 if complete else None,
            "events": events}


def read_ntl(out, prime, powers, terminated, input_grade):
    best = None
    best_word = None
    elapsed_ms = None
    observed = 0
    for line in complete_lines(out, terminated):
        if line.startswith((b"INPUT ", b"BEST ")):
            _, millis, value, coordinates = line.split(b" ", 3)
            word = integers(coordinates)
            score = grade(word, prime, powers)
            assert score == int(value) and (best is None or score < best)
            if observed == 0:
                assert line.startswith(b"INPUT ") and score == input_grade
            else:
                assert line.startswith(b"BEST ")
            best, best_word, elapsed_ms = score, word, int(millis)
            observed += 1
    entered = any(line.startswith(b"START ") for line in out.splitlines())
    complete = any(line.startswith(b"DONE ") for line in out.splitlines()) and not terminated
    return {"solver_call_entered": entered, "solver_returned": complete,
            "verified_candidates_including_best_input_row": observed, "best_squared_norm": best,
            "best_after_wrapper_milliseconds": elapsed_ms, "best_word": best_word}


def verify_stored(n, prime, powers):
    """Recheck each archived NTL witness with no solver invocation."""
    receipt = json.loads((Path(__file__).resolve().parent / "external-results.json").read_text())
    witnesses = []
    for run in receipt["runs"]:
        if run["rank"] == n and run["method"] == "ntl" and "best_word" in run:
            word = run["best_word"]
            assert grade(word, prime, powers) == run["best_squared_norm"]
            assert digest(json.dumps(word, separators=(",", ":")).encode()) == run["best_word_sha256"]
            witnesses.append({"trial": run["trial"], "squared_norm": run["best_squared_norm"]})
    assert witnesses, "No stored witness at this rank"
    return witnesses


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("method", choices=("pari", "ntl", "verify"))
    p.add_argument("instance", type=Path)
    p.add_argument("--real-gram", action="store_true", help="encode each PARI Gram entry exactly as a 256-bit real")
    p.add_argument("--principal-word", type=Path, help="use all 256 shifts of a file saved by public_words.py")
    p.add_argument("--output-dir", type=Path, required=True, help="new run directory")
    p.add_argument("--seconds", type=float, default=90, help="wall limit after setup (default 90)")
    p.add_argument("--ntl-word", default="ntl-word", help="compiled ntl_word.cpp")
    p.add_argument("--gp", default="gp")
    args = p.parse_args()
    if not __debug__ or not (0 < args.seconds < float("inf")):
        p.error("Use standard Python without -O and a finite positive time limit")
    if (args.principal_word or args.real_gram) and args.method != "pari":
        p.error("--principal-word and --real-gram are PARI options")
    path = args.output_dir.resolve()
    path.mkdir(parents=True, exist_ok=False)
    start = monotonic()
    rows, prime, powers, input_hash, basis_hash, index = input_basis(args.instance, args.principal_word)
    n = len(rows)
    if args.method == "verify":
        verified = verify_stored(n, prime, powers)
        output = {"official_sha256": input_hash, "witnesses": verified}
        (path / "result.json").write_text(json.dumps(output, indent=2) + "\n")
        print(path / "result.json")
        return
    if args.method == "pari":
        script = path / "search.gp"
        cap = sum(x*x for x in rows[0]) if args.principal_word else CAP[n]
        stock = 513 if args.principal_word else MAX_PAIRS
        script.write_text(pari_script(rows, cap, stock, args.real_gram))
        command = [installed(args.gp), "-fq", str(script)]
    else:
        basis_file = path / "basis.txt"
        basis_file.write_text("[" + "\n".join("["+" ".join(map(str, row))+"]" for row in rows) + "]\n")
        command = [installed(args.ntl_word), str(basis_file), str(min(n, 32))]
    result = {"rank": n, "method": args.method, "official_sha256": input_hash,
              "basis_sha256": basis_hash, "best_input_row_grade": min(sum(x*x for x in row) for row in rows),
              "sublattice_index_in_original": index,
              "cap": cap if args.method == "pari" else None, "timeout_seconds": args.seconds,
              "platform": platform.platform(), "machine": platform.machine(), "python": platform.python_version(),
              "executable_sha256": digest(Path(command[0]).read_bytes())}
    result["setup_wall_seconds"] = monotonic() - start
    result.update(run_child(command, path, args.seconds))
    out = (path / "stdout.txt").read_bytes()
    result["stdout_sha256"] = digest(out)
    terminated = result["returncode"] != 0 or result["timed_out"]
    if args.method == "pari":
        result["storage_limit_pairs"] = stock
        result["pari_input_representation"] = "256-bit binary-real Gram" if args.real_gram else "integer Gram"
        if args.real_gram and (path / "encoded.txt").exists():
            entries, nonzeros, bits = map(int, (path / "encoded.txt").read_text().split())
            assert entries == n*n and 0 < nonzeros <= entries and bits == 256
            result["exact_gram_roundtrip_entries"] = entries
            result["nonzero_real_entries"] = nonzeros
        if args.principal_word:
            result["generator_sha256"] = digest(json.dumps(rows[0], separators=(",", ":")).encode())
        result.update(read_pari(rows, prime, powers, path, out, terminated, cap, stock,
                                args.principal_word is not None))
        if args.real_gram and result["solver_call_entered"]:
            assert result.get("exact_gram_roundtrip_entries") == n*n
    else:
        result.update(read_ntl(out, prime, powers, terminated, result["best_input_row_grade"]))
    result["verification_and_setup_inclusive_seconds"] = monotonic() - start
    (path / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(path / "result.json")
    if not result["timed_out"] and not result["solver_returned"]:
        raise RuntimeError(f"Solver failed; see {path/'stderr.txt'}")


if __name__ == "__main__":
    main()
