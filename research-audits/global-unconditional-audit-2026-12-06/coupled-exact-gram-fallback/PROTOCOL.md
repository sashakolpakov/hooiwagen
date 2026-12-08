# Bounded original-Gram fallback: fixed protocol

Status: source preparation only. Do not seal or execute before root and
independent source reviews. One sealed run, no retry, no changed seed/basis
or limits after outcomes. This is exponential finite calibration, not a
claim about the unrestricted QP objective.

The sole input is the original 32-dimensional degree-16 coupled graph from
the preceding immutable records. Copy its G,J and verified unimodular U,
the saved U^T G U, and the input-derived energy-45 word. Bind the separately
verified lower bound 34. Do not repeat LLL, call qfminim, use graph-state
arrays or invoke any previous main. Source helpers are antecedents; new
files contain the actual producer and independent checker.

The source preparation is from arithmetic-rounded-products case3, the
incumbent from coupled-bellman-potentials, and the lower bound from the
completed threshold33 component exclusion. The final full-cap record binds
the current UNKNOWN34..45 envelope. Hash all these records and the relevant
independent results. Reuse of their costs is explicit; inherited envelopes
overlap and must not be added twice.

## Limits and exact search

Preparation: 5 seconds, including startup, source verification and GP
qfgaussred. Producer: 30 seconds including startup and publication, at most
1,000,000 processed nodes. Independent checker: 60 seconds including
startup, at most1,000,000 replayed nodes. Outer process group:105seconds.
The GP producer gets a soft deadline 250milliseconds before its remaining
outer process allowance. No cost is inferred from the old LLL timing.

Verify integer symmetric G, J^16=-I, J^T G J=G, unimodular U, the saved
reduced Gram, and the original incumbent. Acquire a positive rational
unit-upper square completion H=R^T diag(d) R and verify that identity
exactly. Use global energy content gcd(Gii,2Gij); this is the existing
arithmetic rounding, not a new theorem.

Search coordinates from index31 down to0, integers in ascending order.
At each processed node, round best-1 down to the energy grid. For suffix
cost used and offset o, use exact integer-square-root bounds for
d_i(z_i+o)^2 <= bound-used. Every interval is complete. Node budget and
soft time checks occur BEFORE incrementing the processed-node counter.
The rejected next call is saved as the frontier and is not a processed node.
All candidate offers are counted, including the one entering that frontier.

Every strict nonzero improvement is checked against H and original G;
update energy and original-coordinate word together, then publish a
replacement checkpoint atomically before another budget check. Energy34
ends immediately by the inherited lower certificate. Otherwise only full
exhaustion proves the returned minimum. A node/time/external stop retains a
validated upper bound and lower34; it never inherits an exclusion from an
unfinished subtree. A child return caused by the lower-bound certificate
is distinguished from complete-tree exhaustion.

## Compact replay record

The GP event digest starts at1 in Z/(2^61-1). For each event, mix its length
and then each signed integer token using h <- (1000003*h+token) mod p.
Rational values are numerator,positive denominator. Events, in order:

* [0,d,grid,initial_best,lower] initialization;
* [1,level,num(used),den(used),best] each processed node (levels d..0);
* [2,level,bound] used-cost rejection;
* [3,level,lo,hi,num(offset),den(offset),bound] exact interval;
* [4,level,value] candidate offer;
* [5,best,z_1,...,z_d] improvement after original-energy verification;
* [6,stop_code,processed,level,num(used),den(used),z_1,...,z_d]
  budget frontier or inherited-lower stop;
* [7,stop_code,best] final completion/stop record.

Stop codes:0exhausted,1node budget,2soft time,3inherited lower reached.
Coordinates in a frontier include the current candidate and any stale lower
coordinates, matching the deterministic traversal; the checker reproduces
them. The digest is an order check, not an exclusion proof or a claimed
collision-resistant commitment. The checker independently reconstructs the
whole deterministic tree/prefix from original G and all its exact intervals,
including chronological incumbent decreases, then compares counters, digest
and frontier. No large per-node JSON transcript is written.

Counters in order: processed_nodes,candidate_offers,leaf_nodes,
nonzero_leaves,used_rejections,empty_intervals,grid_tightenings,
improvements,events. Checkpoint format is a JSON list
[best,word,counts,digest,improvements], where each improvement is
[processed_nodes,best,original_word,reduced_coordinates]. Final search
payload additionally includes stop code,frontier and GP elapsed milliseconds.
Improvement history is bounded by the integer gap45-34.

If an external kill leaves only a checkpoint, its original-coordinate words
are independently checked, but its absent tree completion supports no new
exclusion. If replay times out, preserve the producer record as unverified;
only validated words and inherited bounds survive. No digest or producer
status alone can promote UNKNOWN to EXACT.

## Durability and verification

Exclusive final records, atomic replacement checkpoints, preserved pending
files and complete artifact inventory. Process groups are terminated on
hard limits; startup consumes the stated allowance. Preserve GP stdout and
stderr, generated source, preparation/result/checkpoint hashes, process
times and all failures. No arithmetic, fixture construction, compilation or
algorithm execution occurs before the source freeze.

The pre-checker artifact inventory excludes the mutable active-process
handle, the inventory files themselves, and results/checker/completion/outer
records not yet finalized. The distinct final inventory includes the stable
handle, results, independent results, checker process record and initial
inventory; it excludes only itself and the subsequently published completion
and outer process records. Pending/orphan files are inventoried too. The
outer wrapper best-effort terminates a recorded active group on any panel
exit, including a non-timeout failure.

The independent checker must bind original input and inherited results,
verify exact marking/unimodular transport/decomposition and energy content,
reconstruct every processed node of a completed search, validate partial
frontiers where present, and verify every original-coordinate word. Three
saved-record corruptions target preparation, a word/energy, and tree
digest/counter binding, without rerunning the producer. An interrupted
checker returns PARTIAL. Report truth status and process status separately.

Antecedents: ../public-line-cone/gp_exact_search.py,
../marked-prefix-pruning/search.gp and prepare.gp,
../arithmetic-rounded-products/check_independent.py:verify_unary, and
../INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md. The prior design explicitly
finds no honest prediction that this fixed allocation will finish.
