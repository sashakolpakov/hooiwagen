# Hooiwagen carry on rank 990, index 991, seed zero

The experiment uses 604 coefficient sites of the organizer HNF. The saved
9,139-bit frame has the determinant of its truncated modulus and every
row satisfies that auxiliary HNF. A one-bit lift keeps the same integral
HNF addresses. All 604 lifted rows satisfy the 9,140-bit auxiliary HNF,
and the largest input magnitude needs 83 bits.

The signed-128 worker still stopped after a 160-bit projection refresh.
On its recorded Gram prefix, exact rational projection gave the rounded
size-reduction multiplier `73660826984293846413124`. Each product fits
in the signed-128 range. Subtraction changes physical coordinate zero to
`-211112615120618074321537910102966546721`, which needs 129 signed bits.
This bound applies to that update and row order. The [exact guard
receipt](../../../evidence/61a95eadad2972e5680cea0e539c0eee9b909de630ed31a41ed12fd529dd3c45.gz)
includes the snapshot checksum. The [independent Schur complement
check](../../../evidence/61d14d5a1bbbb3d4e8e071d1196c9fc241114ce0a032ab2445e70fa6d166800a.gz)
verifies all 89 stored rows and the exact update.

The GMP row worker completed the same step using 90.46 native CPU seconds
and 151.71 CPU seconds including the determinant and membership checks.
The largest intermediate magnitude needed 171 bits. The resulting frame
is a basis of the **604-dimensional auxiliary lattice at 9,140 modulus
bits**. The original modulus has 9,900 bits. This run completed a preparation
step and produced zero original-HNF hall vectors.
[GMP timing and frame hash](../../../evidence/8872da06de044cdca89c97cb69378c5d73f58c3c17915a673502ec6edf0578af.gz)

A continuation with the same GMP row worker accepted 9,141, 9,142 and
9,143 bits before reaching its 512-bit row guard at 9,144. The accepted
frame has maximum coefficient magnitude 380 bits. The four attempts and
checkpoint verification cost 273.93 CPU seconds. The 9,143-bit frame
remains available for a continuation with higher projection precision.
[Continuation and timings](../../../evidence/631a5b06316cecd57c5098d90fd0060ee3994a0576c9a15bf85ccee89d140568.gz) ·
[Checked 9,143-bit frame](../../../evidence/69499c0316bd755d8e88cbca4001afcff6aa457f5da944ee29a6ae5555009d1a.gz)

## Replay

Use the original index-991 seed-zero text from the [organizer's rank-990
archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim990.zip).
Its decompressed SHA-256 is
`1abecf4091c669869bb73e37723d78adb7d439f644324a92223166d161b467a0`.
The replay uses Python with `python-flint`, a GMP C++ development library,
and GCC. Run these commands from the submissions directory with the literal
organizer input at `ideal-991-0.txt`.

```sh
registry_dir=$(pwd)
runner_dir="$registry_dir/benchmark-runs/2026-12-17/stock-free-hall"
work_dir=$(mktemp -d)
mkdir "$work_dir/parent"
archive="$registry_dir/evidence"
gzip -dc "$archive/a0a73a4cc62f89e11b80f31fb3e4f347a889cb9775b498dbd240d8639262439e.gz" >"$work_dir/parent/result.json"
gzip -dc "$archive/9cc81bf0547d3ede9dd66abe761bce86a188239fcf9d9c0fa8177d0b39ea4a08.gz" >"$work_dir/parent/precision-checkpoint.basis"
gzip -dc "$archive/75806f2e97078c3807bf07345c81a9e04bfb2c7c8ce263f8cae160882c27a783.gz" >"$work_dir/prepare.cpp"
gzip -dc "$archive/5fb0c326ccc530afc4e7d3d7cc64aa7b3b3d9f7c44ff4deb6864e867da1cc685.gz" >"$work_dir/step.py"
g++ -O3 -std=c++20 "$work_dir/prepare.cpp" -lgmpxx -lgmp -o "$work_dir/prepare"
python3 "$work_dir/step.py" ideal-991-0.txt "$work_dir/parent/result.json" \
    "$runner_dir/benchmark.py" "$work_dir/prepare" "$work_dir/prepare.cpp" "$work_dir/step"
```

The expected result is a checked 9,140-bit auxiliary checkpoint. Row order
and elapsed time can vary with floating-point precision and processor.
The [archived resulting frame](../../../evidence/972b091d523cadc0ea12f3562bf13ad7c0e6aa5f57a9fd1654eddd50eda91cdd.gz)
has the exact hash recorded in the timing receipt.
