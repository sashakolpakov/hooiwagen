"""Check seven signed coefficient vectors against their original organizer HNFs."""

import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def check(record):
    rank, seed = record["rank"], record["seed"]
    fixture = HERE.parent / "cumulative-packing" / f"certificate-{rank}.json"
    if rank == 128:
        fixture = HERE / "organizer-128.json"
    case = next(row for row in json.loads(fixture.read_text())["cases"] if row["seed"] == seed)
    index, root = int(case["P"], 16), int(case["root"], 16)
    assert pow(root, rank, index) == index - 1
    digest = hashlib.sha256(b"[")
    power = 1
    for i in range(rank):
        tail = bytearray(b" 0" * (rank - 1))
        if i:
            tail[2 * i - 1] = ord("1")
        head = -power % index if i else index
        digest.update(b"[" + str(head).encode() + tail + b"]\n")
        power = power * root % index
    digest.update(f"]\n{rank} {2 * rank} {seed}\n".encode())
    digest.update(b"[1" + b" 0" * (rank - 1) + b" 1]\n")
    assert digest.hexdigest() == case["original"]
    word = record["coefficients"]
    assert len(word) == rank and all(type(x) is int for x in word)
    value = 0
    for x in reversed(word):
        value = (value * root + x) % index
    assert value == 0 and 0 < record["q"] == sum(x*x for x in word)
    print(rank, seed, record["q"], digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions to run the verifier.")
    records = json.loads((HERE / "words.json").read_text())
    assert [(r["rank"], r["seed"]) for r in records] == [(128, 0), (128, 1), (256, 0), (512, 0), (512, 1), (1024, 0), (1024, 1)]
    for record in records:
        check(record)
