# Organizer generator reproduction (compat)

`generate_ideal_compat` is a clean-room reimplementation of the Ideal
Lattice Challenge fixture generator (`generate_ideal --index I --seed S`)
with organizer-era semantics and **no NTL dependency** (GMP only).

Why a reproduction is needed: the determinant is drawn from NTL's seeded
PRNG. Modern NTL releases changed the seeded byte stream, so a
modern-NTL build mints different determinants than the organizer's ZIP
fixtures and the submission server. This tool reproduces the
organizer-era (NTL 5.5.2) stream exactly:

- seed expansion: 16 MD5 compression rounds over
  `LE32(i) || seed_bytes || LE(default_md5_tab)`, zero-padded blocks
  (no MD5 length padding); seed 0 contributes **zero** bytes;
- RC4 with the resulting 256-byte key, first 1024 output bytes discarded;
- `RandomLen_ZZ(10*rank)`: little-endian bytes, truncated to
  `10*rank - 1` bits, top bit set;
- adjustment `det -= (det-1) mod index`, then **increment before testing**
  (`do { det += index; } while (!ProbPrime(det, 20))`) — matching the
  organizer's `find_determinant` loop order.

Validated bit-exact against organizer ZIP fixture determinants
(read `../entries.sqlite3` `inputs` + `../inputs/*.hnf.gz`):
the Python prototype matched 372/372 fixtures at rank ≤ 20; run
`validate_dets.py` for the full check at any rank.

## Build / use

```sh
make
./generate_ideal_compat --index 53 --seed 999
```

Output matches the organizer binary byte-for-byte in format: NTL-style
matrix, then `<rank> <index> <seed>`, then the cyclotomic polynomial.

Note on submission: server membership uses these same determinants for
catalog fixtures. Ranks < 52 have no catalog entries and are rejected
pre-check regardless of vector (probed live 27 Dec 2026). Minting
arbitrary seeds at rank ≥ 52 and submitting vectors from the minted
lattices is the seed-lottery lever this tool enables.
