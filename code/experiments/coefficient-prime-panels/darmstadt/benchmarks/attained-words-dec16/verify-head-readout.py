"""Verify the archived two-head comparison on Darmstadt 256/512/0.

Run beside words.json and head-readout.json.gz with standard Python 3.
The signed vectors, section and event identities are checked by integer arithmetic.
The host clocks and terminal-database extrema are recorded benchmark observations.
"""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE_SHA = "c57aee1e73c8f6aee4a3580660e97edf7e650de47f9094a97d5a588df6fc56ca"
HNF_SHA = "c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71"
PRIME = 65537
HEAD = 112
RANK = 134
DIM = 256


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    return json.dumps(value, separators=(",", ":")).encode()


def matrix_product(left, right):
    columns = list(zip(*right))
    assert len(left[0]) == len(right)
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in left]


def combine(coeff, rows):
    assert len(coeff) == len(rows)
    return [sum(x*y for x, y in zip(coeff, col)) for col in zip(*rows)]


def echelon(rows):
    """Reduced row echelon form over the prime field."""
    a = [[x % PRIME for x in row] for row in rows]
    pivots = []
    for j in range(len(a[0])):
        k = len(pivots)
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        inv = pow(a[k][j], -1, PRIME)
        row = [(x*inv) % PRIME for x in a[k]]
        a[k] = row
        for i, old in enumerate(a):
            if i != k and old[j]:
                b = old[j]
                a[i] = [(x-b*y) % PRIME for x, y in zip(old, row)]
        pivots.append(j)
        if len(pivots) == len(a):
            break
    return a[:len(pivots)], pivots


def surviving_rotations(word, reduced, pivots):
    """Every integral row combination must pass each nonpivot-column congruence."""
    v = word[:]
    orbit = []
    for _ in range(DIM):
        orbit.append(v)
        v = [-v[-1], *v[:-1]]
    assert v == [-x for x in word]
    assert len({tuple(w) for w in orbit} | {tuple(-x for x in w) for w in orbit}) == 2*DIM
    readings = [[w[j] % PRIME for j in pivots] for w in orbit]
    candidates = list(range(DIM))
    for j in sorted(set(range(DIM))-set(pivots)):
        column = [row[j] for row in reduced]
        candidates = [t for t in candidates
                      if (sum(x*y for x, y in zip(readings[t], column))-orbit[t][j]) % PRIME == 0]
    return candidates


def authenticate(data):
    P = int(data["modulus"], 16)
    r = int(data["root"], 16)
    assert (data["rank"], data["conductor"], data["seed"]) == (DIM, 2*DIM, 0)
    assert pow(r, DIM, P) == P-1
    first_column = [P]+[(-pow(r, j, P)) % P for j in range(1, DIM)]
    raw = bytearray(b"[")
    for i, entry in enumerate(first_column):
        row = [entry]+[int(j == i) for j in range(1, DIM)]
        raw.extend(("["+" ".join(map(str, row))+"]\n").encode())
    raw.extend(b"]\n256 512 0\n"+b"[1"+b" 0"*(DIM-1)+b" 1]\n")
    assert digest(raw) == HNF_SHA == data["provenance"]["full_hnf_sha256"]

    def hnf_first(word):
        a, rem = divmod(word[0]-sum(x*y for x, y in zip(word[1:], first_column[1:])), P)
        assert len(word) == DIM and rem == 0
        return a

    return hnf_first


def read_arm(arm, rows, hnf_first):
    events = []
    for event in arm["emissions"]:
        c = event["coefficients"]
        assert len(c) == HEAD
        w = combine(c, rows[:HEAD])
        q = sum(x*x for x in w)
        first = hnf_first(w)
        assert q == event["q"] and q > 0
        if "replayed_physical_sha256" in event:
            assert digest(canonical(w)) == event["replayed_physical_sha256"]
            assert first == event["first_HNF_coefficient"]
        events.append((q, c, w))
    assert len(events) == 7
    reported = arm["terminal_minimum"]
    terminal = combine(reported["coefficients"], rows[:HEAD])
    hnf_first(terminal)
    assert 0 <= reported["position"] < arm["terminal_entries"] == 65536
    assert digest(canonical(terminal)) == reported["physical_sha256"]
    assert sum(x*x for x in terminal) == reported["q"]
    q, c, w = min(events, key=lambda entry: entry[0])
    assert q <= reported["q"] and w == arm["best_signed_word"]
    return q, c+[0]*(RANK-HEAD), w


def event_clocks(data):
    scope = data["provenance"]
    records = data["pumped"]["emissions"]
    assert [q["line"] for q in records] == [15, 17, 19, 21, 23, 25, 27]
    assert scope["archive_stage_shapes"] == scope["replay_stage_shapes"]
    schedule = [[pos, size] for pos, size, _ in scope["schedule"] for _ in range(2)]
    assert len(schedule) == 22 and schedule == scope["archive_stage_shapes"]
    assert scope["archive_database_sha256"] == scope["replay_database_sha256"] == data["pumped"]["database_sha256"]
    assert scope["seed"] == 31415927 and scope["one_thread"]
    launch = scope["clock_launch_monotonic_ns"]
    clocks = scope["clock_events"]
    assert len(clocks) == len(records)
    for i, (ev, clock) in enumerate(zip(records, clocks)):
        assert [clock["step"],clock["after_bgj1"]] == scope["replay_step_event_flags"][i]
        wall_ns = clock["monotonic_ns"]-launch
        cpu_us = clock["user_us"]+clock["system_us"]
        assert wall_ns == round(ev["native_wall_since_launch"]*1e9)
        assert cpu_us == round(ev["child_cpu_at_emit"]*1e6)
        assert ev["native_wall_since_launch"] <= ev["parent_verified_wall"]
        if i:
            assert clocks[i-1]["monotonic_ns"] < clock["monotonic_ns"]
    for name, pred in (("First public improvement", lambda q: q < 601161490),
                       ("First record", lambda q: q <= 467271775)):
        ev = next(e for e in records if pred(e["q"]))
        print(f"{name} q={ev['q']}, {ev['child_cpu_at_emit']:.3f} child CPU s, "
              f"{ev['native_wall_since_launch']:.3f} wall s from sieve launch")


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O to check the certificate.")
    raw = (HERE/"head-readout.json.gz").read_bytes()
    assert digest(raw) == FIXTURE_SHA
    data = json.loads(gzip.decompress(raw))
    assert data["format"] == 1
    hnf_first = authenticate(data)
    initial = data["original_basis"]
    U, V = data["transform"], data["inverse_transform"]
    assert len(initial) == RANK and all(len(row) == DIM for row in initial)
    for m in (U, V):
        assert len(m) == RANK and all(len(row) == RANK for row in m)
    eye = [[int(i == j) for j in range(RANK)] for i in range(RANK)]
    assert matrix_product(U,V) == eye
    pumped = matrix_product(U, initial)
    assert matrix_product(V,pumped) == initial
    for name, frame in (("initial", initial), ("pumped", pumped)):
        assert digest(canonical(frame)) == data[name]["archive"]["canonical_rows_sha256"]
        for row in frame:
            hnf_first(row)
    eche, piv = echelon(initial)
    assert len(piv) == RANK
    # The map from the pumped head to the last 22 initial coordinates has
    # the maximum possible rank already modulo 65537, so also over Q.
    _, tail_piv = echelon([row[HEAD:] for row in U[:HEAD]])
    assert len(tail_piv) == RANK-HEAD
    intersection = HEAD-len(tail_piv)
    assert intersection == 90

    q0, c0, w0 = read_arm(data["initial"], initial, hnf_first)
    q1, c1, w1 = read_arm(data["pumped"], pumped, hnf_first)
    assert (q0, q1) == (546724354, 467271775)
    words = json.loads((HERE/"words.json").read_bytes())
    [listed] = [w for w in words if (w["rank"], w["seed"]) == (DIM, 0)]
    assert listed["q"] == q1 and listed["coefficients"] == w1
    # The row basis has full rational rank. Its integral coordinates are unique.
    for w, c, conversion, frame, outside in ((w0,c0,V,pumped,21),(w1,c1,U,initial,17)):
        other = combine(c, conversion)
        assert combine(other, frame) == w and sum(bool(a) for a in other[HEAD:]) == outside
        assert surviving_rotations(w,eche,piv) == [0]
    print("Same integral rank-134 section. Head intersection rank 90.")
    print("q=546724354 needs 21 rows beyond 112 in the pumped frame; "
          "q=467271775 needs 17 in the initial frame.")
    print("For each winner only its two signs belong to the common section across 512 signed rotations.")
    event_clocks(data)
    print("Verified all 14 intermediate emissions and both recorded terminal-minimum witnesses.")

if __name__ == "__main__":
    main()
