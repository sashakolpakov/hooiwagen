# Independent document-only transfer review

The experiment auditor fully read [PROPOSAL.md](PROPOSAL.md),
[PROTOCOL.md](PROTOCOL.md), and the
[nearest-neighbor transfer theorem](../NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md).
The fixed design passes mathematical and resource review. This is approval of
the design for possible source preparation, not authorization to construct
fixtures, import sources, compile, seal, or execute. No such work was performed
for this review.

## Exact source and quotient acquisition

The dual-sum formula (I*+Z^n)*=I intersect Z^n is valid for full ordinary rational
lattices. Keeping the full denominator-cleared image and its Smith
determinantal index is essential; primitive saturation would destroy the finite
quotient. Inclusion of the generators in W plus equality of the determinant
with the generator matrix's determinantal divisor certifies the whole image.
Consequently H=D W^{-T}, its integrality, and integrality of B^{-1}H certify the
actual intersection and both indices.

For prime p, a nonintegral row of H^{-1}, multiplied by p, gives a nonzero
syndrome. Its kernel has index p, hence equals M once aH=0 is checked.
The first nonintegral B-column generates I/M. The coordinate-derived lambda
is only a candidate until H^{-1}(Tv-lambda v) is verified integral. The dyadic
identity lambda^n=-1 then gives exact order 2n, so the stated orbit counts are
correct. The p=1 branch is explicitly separate.

Centering cv=r/p+w gives z=w+m and therefore a dot z=a dot w, confirming the
sign of the affine syndrome. Neither r/p nor w is incorrectly assumed to lie
in I. Full orbit coverage is legitimate because T preserves I, M, the physical
box and the coupled energy. The original-word map B^{-1} is checked afresh.
The archived canonical minimum and theta answer are not inputs to this proof.

The fixed controls are consistent. The index-5 embedding is a rational
orthogonal complex rotation commuting with the negacyclic marking. The
index-17 Cayley quotient is orthogonal because T commutes with T^T, and the
numerator/denominator ideals are distinct conjugate primes of norm 17.
Their original metrics remain 3I+T+T^T. The scheduled fresh checks, rather
than these hand observations alone, must certify the constructed instances.

## Bellman certificate and complete closure

The initialization includes exactly one finite cell for each fixed first digit.
Every actual path gives its accumulated syndrome, last digit and nonzero flag.
The transition square and adjacent cross term, followed by the final negative
wrap term, sum to the exact scaled original energy. At n=2 the positive
internal cross term and negative closure cancel, as required by T+T^T=0.
All first digits and all quotient orbits are charged.

Inductively, all-edge inequalities imply a stored target cost is no greater
than its true Bellman minimum. An attained predecessor gives a real path with
that stored cost and proves the reverse inequality. Requiring a finite target
for every edge from a finite predecessor also certifies unreachable entries.
The least-predecessor condition verifies the deterministic tie rule. These
checks need no independent minimization table. Initialization, all terminal
syndromes/flags, all wrap terms and global tie ordering must still be checked;
checking only the winning terminal would not suffice.

The metric lower bound q'(y)>=||y||^2 and an original incumbent at most 9 make
the physical box [-3,3]^n globally complete. No prefix is discarded by cost.
A completed context alone cannot supply a global lower bound: exactness needs
the full prescribed context schedule and original-coordinate witness check.
A separately validated word from an interrupted prefix can only improve the
upper bound. The inherited analytic lower 7 is not used for pruning.

## Integer and payload bounds

Since |t_i|<=3p, each square contributes at most 27p^2 and each cross term at
most 18p^2 in absolute value. There are n squares and n cross terms including
closure, so 45np^2 bounds every complete path; it also safely bounds every
prefix. The displayed largest bound 53,638,560 is correct. Signed64 arithmetic
has ample room, provided INF never enters finite arithmetic and operands are
converted before multiplication. Previous-state indices are below 2pA and fit
unsigned32; the sentinel must remain distinct from every valid index.

The conservative sums in the protocol are correct: 17,103,352 transition offers
and 2,443,336 table cells across the four cases. Twelve-byte cells consume
29,320,032 bytes, below 32 MiB. The 20-million offer cap covers the complete
specified traversal. Predecessor/cell, terminal, initialization and corruption
checks have separate counters. Published binary records must reject incorrect
lengths, extra/truncated cells, invalid sentinels, malformed headers and parameter
hash mismatches; only atomically completed contexts support a proof. JSON,
headers, logs, temporary files and process RSS are not silently identified with
the table-payload bound.

The producer compilation and separately compiled certificate checker are charged
within the stated phases. The post-seal 130-second envelope includes all phase
startup/coordination overhead; the separate constructor/seal envelope is 10
seconds. These are reviewed allocations, not predicted runtimes. A hard stop
can leave work beyond the last durable counter snapshot; the protocol correctly
labels such counts a prefix while charging all elapsed time.

## Controls, negative tests and scope

The three exhaustive original-coordinate controls contain 2401, 49 and 2401
words, totalling 4851. Their complete reference boxes follow from the original
metric lower bound and the energy-3 basis witness. The two rational embeddings
exercise fractional membership and quotient acquisition rather than a changed
hard minimum.

All four negative controls target distinct obligations. Changing the syndrome
must be rejected against the original full intersection; dropping an orbit must
fail exact coverage. In the p=1 control the +3 first/last terminal is finite
without pruning, and reversing its wrap sign changes its value by 36, so the
closure corruption is nonvacuous even if that terminal is not optimal. The zero
path tests both its flag and the original nonzero-word requirement. Good fixture
checks must occur outside rejection catchers, as specified.

The planned method depends polynomially on the numerical prime index and digit
alphabet. It does not acquire arbitrary canonical embeddings, run in polynomial
log(index), or prove global quasipolynomial coverage. The source/checker schema,
complete implementation, partial-output handling and compiler/process containment
still require reciprocal and parent review before any execution authorization.
No mathematical executable or historical verifier was invoked for this audit.
