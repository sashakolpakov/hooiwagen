# Sparse parity supports and exact mod-four sign lifting

Design only. No new arithmetic, fixture construction or optimizer run has
occurred. This is a distinct acquisition/readout test on the unresolved dense
degree8 Q4 graph (original case2), preserving all earlier failures. The degree16
case has the separate [structural diagnosis](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-graph-structure/result.json).

## Input and incumbent hypotheses

Copy only original id,n,G,J and the previously verified metric basis U from
the frozen arithmetic-rounded-products input/preparation. No H, Q, old flag,
minimum, graph word, factor or canonical embedding is supplied. Recompute a
valid incumbent from U. Scan all signed combinations with support1,2,3 in U,
fixing the first sign positive, in support-size/lexicographic/sign order. There
are 16+2*C(16,2)+4*C(16,3)=2,496 proposals. Price every one; no early stopping
or adaptive second basis. Test every improving word against original G.

Acquire a canonical graph chart by testing the written block form. The lower
Gram block must be Q^2 I, with positive integer Q; set H=G21/Q and require
integer H, G11=I+H^T H, G12=Q H^T, and Q=4. Verify the resulting integer
physical map M=[[I,0],[H,4I]] satisfies M^T M=G and intertwines the supplied
marking with two negacyclic blocks. Unsupported input returns UNKNOWN.
Thus a physical word (x,y) belongs exactly when y-Hx=0 mod4. Chart recognition
is structural and basis-dependent, not a general integer-embedding oracle.

## Complete support acquisition

Set K=min(incumbent-1,5). Let A=[-H,I] mod4. A parity support S is feasible
only when the xor of its columns in A mod2 is zero. Acquire EVERY such support
of weights1..K by an exact syndrome meet-in-middle join. For weight w, split
its sorted support into its first floor(w/2) and last ceil(w/2) entries. Hash
syndromes of subsets of each size, join equal buckets, then require disjoint
ordered halves. This gives a unique representation of every support and prices
all hash entries, matching pairs and rejected joins. The largest subset size
is3; the 16-coordinate dictionary has at most697 subsets including the empty
one. No support is sampled or discarded because its signs look difficult.

For squared norm at most5, every odd coordinate is ±1 and every nonzero even
coordinate is ±2. At most one even coordinate occurs. Thus a complete context
is a parity support S with indicator r, and either no even coordinate or one
coordinate j outside S with even value±2, subject to |S|+4<=K. The empty
parity support allows only one±2; the origin is excluded.

## All signs in one exact linear system

Write a signed odd word as r-2 E_S s, with s in F2^|S|. For a chosen even
coordinate use +2e_j (the opposite sign has the same congruence and energy).
The graph constraint is exactly

    A_S s = A r/2 + A e_j   (mod2),

with the last term absent when there is no even coordinate. Division by2 is
integral because S has zero parity syndrome. For an empty S this is a
zero-variable consistency test. Exact GF2 elimination either returns one
solution or a left-null witness lambda with lambda^T A_S=0 and
lambda^T rhs=1. No enumeration of the 2^|S| sign choices is needed.

A solution yields a physical graph word with energy |S| or |S|+4. Recover its
original integer coordinates (x,(y-Hx)/4), verify integrality and the original
G-energy. Process all contexts through K even after a witness is found; choose
the least energy among verified candidates and the input-derived incumbent.
Every context has fixed energy, so one solution suffices for its attainable
minimum. Complete rejection through K proves lower bound K+1. If that meets an
attained incumbent, or a smaller attainable context is found after all lower
ones are covered, return EXACT. Any budget interruption retains only UNKNOWN
and its last verified witness/lower prefix.

## Fixed limits and independent review

One input; producer20 seconds including startup; checker30 seconds; aggregate
60 seconds. Cap100,000 syndrome matching pairs and100,000 contexts. The fixed
proposal list, caps, inputs, sources and independent checker must be reviewed
and frozen before execution. Run once; no tuning or retry. Atomic checkpoints
retain all failures, incomplete coverage and current valid incumbent.

The independent checker reconstructs the graph from original G,J, verifies
the 2,496 incumbent hypotheses independently, enumerates all256 binary code
words using the systematic graph representation (not the producer's join),
and checks full support/context coverage, every left-null obstruction and
every original-coordinate word. It must reject corrupt support coverage,
lift obstructions and witnesses. Old optimizer/checker mains are not rerun.

Report every failed proposal/join/lift, resource exit, source binding and
startup/checking time. Reused metric-preparation time is separate. For fixed
numerical cap5 the support acquisition is polynomial in dimension; allowing
the threshold to grow changes its exponent. This is a bounded modular exact
operation, not a QP algorithm for arbitrary lattice SVP.
