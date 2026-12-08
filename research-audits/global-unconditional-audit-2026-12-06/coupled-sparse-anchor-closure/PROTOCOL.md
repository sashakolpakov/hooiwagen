# Fixed threshold-30 sparse-anchor closure

Predeclared before execution. This is a new readout of immutable arrays, not
another Bellman pass or an adaptive threshold scan. The only threshold is30.

Bind original input, Bellman preparation/results/independent replay, four
array hashes, and the preceding gap-cover result/freeze. Acquire all anchors
T={u:h1<=44,max_k(hk-h(k-1))<=30} in one newly charged array scan. Since the
maximum includes h1, values h1>30 may skip the other three reads. Require ten
distinct anchors, consistent with the frozen histogram, otherwise preserve an
inconsistency failure. No anchor indices are supplied. State indices retain
the SAVED P=19 alphabet even though new actions satisfy |x|<=7.

Every nonzero coefficient of a through-30 word can be signed and rotated to a
positive first coefficient. Its boundary lies in T for x>0 and in -T for x<0.
Let W=T union(-T), negating residue digits modulo8 and the previous coefficient.
The bound q>=sum x_j^2/2 gives |x_j|<=7. The x=0 nonzero branch costs>=128.

For each signed state and each sign-eligible nonzero x, emit that action then
exactly0,...,15 zero actions. Consider ALL zero-run lengths, even after hitting
an intermediate anchor. Save all16 prefix records per action:140 actions and
2,240 prefixes before filtering. Use exact cheapest-y transitions; one midpoint
tie representative suffices. Keep a macroedge iff its endpoint is in W and
its cost<=30. All local costs are nonnegative.

For every start u in T, in increasing index order, minimize on(length,state),
lengths0,...,16. First action must be positive. Edges have positive length,
so this is an acyclic DP with one predecessor per minimum. Require exact
length16 and final state -u. Complete all ten starts even if one succeeds,
then choose the least-energy reconstruction. Save every finite DP entry and
all attempted transitions, length/sign/cost rejects, updates, ties and losses.

Completeness: replace y by its cheapest congruent representative, choose a
positive first nonzero x, and split at successive nonzero x positions. Every
block is listed, including the final zero run ending at the twisted boundary.
Reconstruct any successful path's16(x,y) pairs and verify original
k=(y-Hx)/8 is integral and original G energy equals its cost.

No closure gives the lower bound31 with inherited upper45. A cost30 word plus
the established lower30 proves exact minimum30. A verified cost below30 is
saved as an inconsistency, never silently reconciled. A stopped run is UNKNOWN.

Producer20 seconds, independent checker20 seconds, aggregate45 seconds,
including startup. Source seal separately timed. One execution, no resume,
retry or threshold increase. Atomic outputs/checkpoints preserve failures.

The checker proves anchor completeness from ten distinct passing states plus
the previous histogram count ten, using40 direct reads (no second full scan).
It uses an independent ONE-DIGIT DP: first action positive; later zeros allowed
everywhere, nonzeros only at sign-compatible anchors; explicit integer-y
minimization and pending-check updates; length16 and negative terminal. It
compares minima, validates original words and checks all bindings/counters.
Inherited costs are separate, not double-counted. No general sparse-locus or
quasipolynomial closure guarantee is asserted.
