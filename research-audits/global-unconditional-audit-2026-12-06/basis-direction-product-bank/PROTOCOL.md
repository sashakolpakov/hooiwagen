# Fixed basis-direction bank protocol

This implements the [approved proposal](PROPOSAL.md). Before sealing, only
source/AST inspection and reads of saved records have occurred; no new
direction bank, norm score, child search or checker arithmetic has run.

Use all eight original G,J,n inputs and saved verified U,C data from
arithmetic-rounded-products. build_inputs.py strips every old image,
hypothesis, cover, minimum and witness. Hash the complete saved source
records as provenance, but give the solver only the stripped panel.
Revalidate integral positive metric, cyclotomic action, unimodular U,
equivariant rational C, and exact field metric/inverse. No fresh LLL runs.
The incumbent is the least-energy COLUMN OF U, recomputed from the original
Gram. Clear any input metric denominator, retain original rational energies,
and apply the exact energy-content cap before testing.

Process every one of the 2n columns in increasing index, including duplicates
and columns not shortest in the basis. For w=Ue_j and v=C^-1 w, construct
raw a=h(.,v) and b=(-v1,v0), then normalize each by its first nonzero field
coefficient. Save raw forms and scaling factors. Verify the raw original
a-map equals [w,Jw,...,J^(n-1)w]^T G; verify the b-map kills that orbit and
has rank n; verify exact dual orthogonality.

The unordered pair of normalized forms is the deduplication key. Its first
occurrence retains the original (a,b) order; later columns record reversal.
The complete column-to-flag map is output. This does not make U canonical.

Evaluate ALL unique flags in first-occurrence order regardless of passing
scores. Each supplies two single-ray tests and a sharp pair test. Exact
image ideals come from original-lattice chart columns, using pinned Gaussian
column elimination and full primitive relative-norm divisors. Multiplicative
field norm gives the pair constant kappa_a*kappa_b/4^(n/2); save the field
element eta_aa*eta_bb/4 for independent verification. Fixed Fock powers1,2,4
and inherited powers are diagnostics, not alternative cover gates.

After full evaluation select the FIRST passing item in lexicographic order
(flag index, single a, single b, pair). No best-score, easier-child or
known-outcome selection occurs. Acquire all children in the original lattice.
Use the earlier determinant/grid test and at most two strict-improvement
unary calls, each capped at25,000 processed nodes and5 seconds. Do not retry
an alternate cover if a child stops. Complete readout certifies the minimum;
otherwise UNKNOWN retains a verified original-coordinate witness. Distinguish
a complete decline from an incomplete bank prefix. Retain all eight outcomes.

Incremental work includes validation, every direction/duplicate, all images
and tests, failed work, readout, serialization and independent checking.
Separately report saved metric preparation times and the old full
worker-process cost plus fixture/seal time as a conservative inherited-cost
envelope. These overlapping intervals must NOT be summed twice. No inherited
computation is declared free and no old main is rerun.

Fixed limits:45 seconds per case;100,000 Gaussian Euclidean divisions;
90 seconds for checking;480 seconds aggregate. Unary calls fit within each
case cap. Atomic checkpoints retain complete JSON and exclusive final records
preserve failures. Process-group deadlines include imports/descendants.
Preparation-copy and sealing are separately timed. No retuning or rerun is
authorized by an incomplete result.

The independent checker imports no producer. It may reuse pinned independent
arithmetic/image/child helpers, adding original flag identities, full column
deduplication/schedule, all tests and first-cover selection. Check image and
child lattices with integer inclusion/Smith invariants and replay completed
and stopped unary trees. Three fixed corruptions target a raw flag, a score
and a child witness where available; disclose unexercised branches.

No canonical-unitary, class-group or spectral-factor recognition backend is
added to this fixed panel. General success probability, unrestricted bank
capture and quasipolynomial child optimization remain unproved.
