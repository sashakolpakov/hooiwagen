"""Replay four finite source-draw bounds using the imported certified frame data."""
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
import gzip
import json


HERE = Path(__file__).resolve().parent
UPPER_FACTOR = Fraction(2**30 + 1, 2**30)
DITHER_MEAN = Fraction(64**2 + 2, 12 * 64**2)


def ceil(x):
    return -(-x.numerator // x.denominator)


def ceil_sqrt(x):
    floor = isqrt(x.numerator // x.denominator)
    return floor + int(floor**2 < x)


def organizer(case, board):
    n, seed = case["rank"], case["seed"]
    index = int(case["index_hex"], 16)
    root = int(case["root_hex"], 16)
    assert pow(root, n, index) == index - 1
    digest = sha256(b"[")
    power = 1
    for i in range(n):
        tail = bytearray(b" 0" * (n - 1))
        if i:
            tail[2*i-1] = ord("1")
        head = -power % index if i else index
        digest.update(b"[" + str(head).encode() + tail + b"]\n")
        power = power * root % index
    digest.update(f"]\n{n} {2*n} {seed}\n".encode() + b"[1" + b" 0"*(n-1) + b" 1]\n")
    assert digest.hexdigest() == case["original_hnf_sha256"]
    assert board**(n//2) < n**n * index < (board+1)**(n//2)
    return index


def price_widths(s, case, lower, expected_draws):
    """The reviewed direct-list implementation's integer and memory allowances."""
    n, k, levels = s["n"], s["k"], s["ell"]
    h, v = s["heights"], s["multipliers"]
    norms = case["squared_row_norms"]
    assert len(norms) == n and all(type(t) is int and t > 0 for t in norms)
    lengths = [ceil_sqrt(Fraction(z)) for z in norms]
    max_fine = max(Fraction(2)**(vi-hi)*length for vi, hi, length in zip(v, h, lengths))
    input_extent = sum((1 << vi)*length for vi, length in zip(v, lengths))
    radius = (ceil(input_extent + 4*max_fine) + 1) * prod(
        2 + ceil_sqrt(z/p) for z, p in zip(norms, lower)
    )
    scale = 64 << max(0, max(hi-vi for hi, vi in zip(h, v)))
    coordinate_bits = 1 + (scale*radius).bit_length()
    m = int(s["initial_samples"])
    batch_bits = m.bit_length()
    hash_bits = sum(h)
    surplus = sum(v) - hash_bits
    operand_bits = 16*(n+1)*max(norms).bit_length() + 8*(
        coordinate_bits + batch_bits + hash_bits + max(h+v) + levels + 20
    )
    memory = 4*m*(n*coordinate_bits + 2*hash_bits + surplus + 5*batch_bits + 128)
    memory += 100*n*n*operand_bits
    work = 100*n**4 + ceil(expected_draws)*100*(
        n*n + 64*n + k*n + n*levels + batch_bits + hash_bits + surplus + 128
    )
    op_bound = case["basic_ops_exponent"]
    memory_bound = case["workspace_exponent"]
    assert work < 1 << op_bound and memory < 1 << memory_bound
    return coordinate_bits, operand_bits, op_bound, memory_bound


def verify(case, draw_exponent):
    raw = (HERE / case["schedule_file"]).read_bytes()
    assert sha256(raw).hexdigest() == case["schedule_sha256"]
    s = json.loads(raw)
    n, seed, board = s["n"], s["seed"], s["board"]
    assert (n, seed) == (case["rank"], case["seed"])
    assert case["original_hnf_sha256"] == s["orig"]
    assert case["physical_basis_sha256"] == s["frame"]
    index = organizer(case, board)
    lower = [Fraction(a)*Fraction(2)**e for a, e in case["squared_pivot_lower_dyadics"]]
    assert len(lower) == n and all(p > 0 for p in lower)
    product = prod(lower)
    assert product <= index**2 <= product*UPPER_FACTOR

    fine, period = s["heights"], s["multipliers"]
    widths = s["costs"]
    levels, k, L = s["ell"], s["k"], s["L"]
    assert len(fine) == len(period) == n and len(widths) == levels
    assert all(type(x) is int and x >= 0 for x in fine + period + widths)
    assert levels > 0 and k >= 2 and k % 2 == 0 and L > 1
    assert sum(widths) == sum(fine) == s["hash_bits"]
    assert sum(period) == s["input_bits"]
    diameter = sum(p*UPPER_FACTOR * Fraction(4)**(v-h) for p, v, h in zip(lower, period, fine))
    assert diameter == Fraction(s["energy"])

    # Each stage discards at most k-1 records per prefix bucket.
    r, M = 1 << levels, int(s["initial_samples"])
    discarded = (k-1)*sum(1 << (j+w) for j, w in enumerate(widths))
    terminal = ceil(Fraction(M-discarded, r))
    assert terminal == int(s["min_outputs"])
    active = M
    for w in widths:
        active = ceil(Fraction(active-(k-1)*(1 << w), 2))
        assert active > 0
    assert active >= terminal >= Fraction(L-1, L)*M/r
    a, d, c = (case[key] for key in ("small_fraction_den","zero_fraction_den","large_fiber_log"))
    assert a > 1 and d > 1 and c >= 0
    assert (1 << sum(period)) >= 6*a*(1 << (sum(fine)+c))
    assert (1 << c) >= 6*d
    # 64^n dithers, and up to (k-1)^levels transcripts per dither.
    assert Fraction(M, a) >= 6*n + 4
    assert Fraction(terminal, d) >= 6*n + levels*(k-1).bit_length() + 4
    quota = Fraction(L-1,L)*Fraction(d-1,d) - Fraction(1,a)
    assert quota > 0
    assert r*Fraction(k,k-1)**levels*DITHER_MEAN*diameter <= quota*board
    expected = Fraction(8*M, 7)
    assert s["expected_draws_bits"] == draw_exponent
    assert 1 << (draw_exponent-1) <= expected < 1 << draw_exponent
    coord, operand, ops, mem = price_widths(s, case, lower, expected)
    print(f"{n}/{seed}: B={board}, input/hash bits={sum(period)}/{sum(fine)}, "
          f"expected draws <2^{draw_exponent}, coordinate/operand bits={coord}/{operand}, "
          f"basic operations <2^{ops}, workspace bits <2^{mem}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this verifier with Python assertions enabled.")
    cases = json.loads(gzip.decompress((HERE / "frames.json.gz").read_bytes()))
    assert [(c["rank"], c["seed"]) for c in cases] == [(512,0),(512,1),(1024,0),(1024,1)]
    for case, exponent in zip(cases, [100,104,605,612]):
        verify(case, exponent)
