# Exact verification by quartic row operations

The first 1,977-bit reduction stage on organizer fixture 1,024 / 2,048 / 0
committed 315,995 shears and 3,551 swaps. The reconstructed descriptor and
instrumented worker outputs matched the saved bytes. The checker
replayed the integer operations and verified all 262,144 coefficients.
[Matched timing and hashes](../../../../evidence/5e44d6a050b1059b0008398f2bc6804214efd83a23d152f58ed568d83baf05f2.gz)

| Measured scope | CPU seconds | Elapsed seconds |
| --- | ---: | ---: |
| Descriptor reconstruction | 0.634 | 0.634 |
| Instrumented native reduction and operation log | 6.292 | 6.228 |
| Independent operation replay and matrix check | 5.708 | 5.708 |
| Full exact determinant on the same matrix | 75.181 | 75.183 |

The replay starts with the identity over \(\mathbb Z[z]/(z^4+1)\).
Each shear is an exact integral transvection. Each quartic row swap
exchanges two blocks of four integer rows and has real determinant
\(+1\). The checker requires a complete log and checks all final
matrix coefficients against the native output. Original HNF membership
and acceptance of a precision step are checked separately by the carry.

Run the following commands from this directory with a C++17 compiler and
GMP development libraries.

```sh
c++ -std=c++17 -O3 -DNDEBUG verify_ops.cpp -lgmpxx -lgmp -o verify_ops
gzip -dc ../../../../evidence/984effcf82cc500ec0e4384eb27293c5bb2f3b3b3935c2d21ca12bc75739e12d.gz > committed.ops
gzip -dc ../../../../evidence/ba7982776d6d31daaea7fd0fbd62f28ff580d672ae60de2a56e73b95107412d4.gz > native.stdout
./verify_ops committed.ops native.stdout
```

To repeat the native stage, build the instrumented worker and recover its
recorded descriptor.

```sh
c++ -std=c++17 -O3 -DNDEBUG reduce_gmp_trace_ops.cpp -lgmpxx -lgmp -o reduce_gmp_trace_ops
gzip -dc ../../../../evidence/2c85c00412c8c88c89ea2b1a53925765a7669f06f0a05923d698f145a8d9ceec.gz > descriptor.bin
./reduce_gmp_trace_ops 16000 repeated.ops < descriptor.bin > repeated.stdout 2> repeated.stderr
./verify_ops repeated.ops repeated.stdout
cmp native.stdout repeated.stdout
```
