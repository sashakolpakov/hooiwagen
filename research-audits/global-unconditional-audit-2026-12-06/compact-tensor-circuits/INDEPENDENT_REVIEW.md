# Independent cardinality-circuit review

The checker was written independently of the builder and imports neither the
builder nor a polynomial-identity-testing package. It validates the local
distributive recurrences, all topological references, canonical rational
constants, the shared equality-ideal derivation, and the final divided
difference and normalization. The proof rule uses the explicit shared-factor
identity P_j(s+1)−P_j(s)=(j+1)P_{j−1}(s), not an unpriced circuit-equality oracle.

Before freezing, the wrapper was corrected to propagate a failed or timed-out
worker as a nonzero process exit. Its 30-second child deadline covers the whole
pure-Python panel; no child launches descendants. The result file is replaced
atomically after each completed case. Failures would preserve partial results
and the process record. No construction had been run before the freeze.

The single saved execution passed. Post-run read-only inspection independently
matched all five frozen source hashes and all four certificate hashes, byte
lengths, dimensions and node counts. The controls use m=3,15,63,127. The largest
proof has 67,828 nodes, 1,470,848 serialized bytes, and a largest explicit rational
constant of 713 bits. Its independently checked certificate degree after known
zero simplifications is 128; the raw syntactic degree is 130 because the circuit
retains multiplication by literal zero. Both figures are reported. The final
expanded polynomial is of course the constant −1; certificate degree describes
the intermediate identity terms, not the simplified output polynomial.

The stored small coefficient expansions at m=3 and m=5 both give exactly −1.
A modified local transcript reference is rejected. The full process took
0.38011 seconds, including startup; the panel recorded 0.27726 seconds. These
are single-run observations, not timing-distribution estimates. This review did
not rerun construction or replace a result.

The artifact establishes a polynomial-size, deterministically checked shared
proof for this Boolean cardinality family. It gives a concrete example where
linear degree need not require an expanded high-dimensional moment matrix.
It does not bound circuit size or acquisition time for general lattice
thresholds, and does not by itself supply a global SVP algorithm.
