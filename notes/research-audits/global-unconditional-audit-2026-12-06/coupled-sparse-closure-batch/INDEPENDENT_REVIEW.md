# Independent review of the threshold-31/32 closure batch

The frozen run correctly excludes both thresholds and establishes
**33 <= minimum <= 45** for the bound original degree-16, modulus-8
coupled graph. Its overall mathematical status remains `UNKNOWN`.
Thresholds 33 through 44 were declined by the predeclared 1,000-anchor
limit; this run does not certify their exclusion or an exact minimum.

The independent checker was written without importing the producer. It
uses a direct one-digit recurrence, allows zero actions at transient
states, selects the nearest admissible y by an explicit integer
minimization, and checks the negated length-16 terminal state. The
producer instead contracts a nonzero action and every following zero-run
prefix into macroedges. Every byte of all 878 completed anchor tables
agreed: 98 tables at threshold 31 and 780 at threshold 32, totaling
21,012,136 bytes. This comparison checks all intermediate anchor costs,
not just the final rejection.

The checker separately reconstructs all 221,632 action prefixes, their
signed endpoints, costs, prefix hashes, and the complete binary edge
files. It replays producer counters only after the direct recurrence has
established the values. Saved-state indices consistently use the original
19-column encoding, while the new action limits are 7 and 8. Equal-cost
y choices have the same next residue state; the fixed lower-y tie rule
agrees with the producer.

The 780 union anchors are complete by their distinct indices, 3,120
direct scalar reads from the four original arrays, and the previously
sealed complete gap histogram. Four additional reads exercised the
anchor corruption rejection. Current array bytes were hashed against
the frozen inventory before the spot reads. This is not an independent
second full value scan; the histogram remains an explicit certified
dependency. The earlier exclusion through 30 and the original
energy-45 witness are also bound and checked.

At threshold 31 there were 1,372 nonzero actions, 21,952 prefixes, and
zero retained macroedges. At threshold 32 there were 12,480 actions,
199,680 prefixes, and 210 retained edges. The 780 start computations made
105 macroedge offers and updates, with no length-16 twisted closure.
The independent digit recurrence made 14,661 action attempts. Thus
nontrivial macroedge relaxation was exercised in this batch, unlike the
preceding threshold-30 control. Ties, domination, interrupted output,
operation caps, and successful witness reconstruction were not exercised.
Three fixed corruptions were rejected.

The single wrapper completed in 11.012646625 seconds. The producer's
internal time was 3.280416458 seconds; the independent check took
7.327107041 seconds internally and 7.411563833 seconds including process
startup. The timing includes the declared new acquisition, artifact
writing, source/data bindings, and checking. It does not replace or erase
the costs or `UNKNOWN` statuses of the earlier frozen runs.

Post-run review recomputed all 26 frozen hashes and all 1,761 artifact
inventory hashes, and checked result/checker/manifest bindings. It did
not run any producer, checker, old main, new Bellman pass, or numerical
array scan. The result hash is
`11d08206e6a20a4dd821f753a1045e36cd2cc2fe0bd437d413761151383267e9`;
the frozen-manifest hash is
`9b8d17844fd4293f4141ed34a482a22a6d672f50a97a6541ad7f478e0c15ec5e`.

This is a finite, input-derived exclusion certificate and an improvement
to the remaining test interval. No bound here makes anchor acquisition
or closure uniformly quasipolynomial on arbitrary input lattices.
