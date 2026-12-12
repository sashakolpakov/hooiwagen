# Same-state Bellman gap cover

The single sealed read-only scan proves **30 <= minimum <= 45** for the
recorded degree-16 coupled graph. It improves the preceding summary lower
bound of 28, but does not exclude cap 44. The original Bellman run remains
frozen with outcome UNKNOWN. No Bellman layer, optimizer or old checker was
rerun, and the pass count was not extended.

For each eligible boundary state u, all four inequalities

    h_k(u)-h_(k-1)(u) <= q

hold simultaneously for a genuine anchored closed word of energy q. The scan
therefore computes the stronger shared-state bound

    min_(u: h1(u)<=44) max_(k=1..4) [h_k(u)-h_(k-1)(u)] = 30.

Words outside the cap already have energy at least 45, and the separate
nonzero x=0 branch has energy at least 128. The original verified word has
energy 45. No state attaining this relaxation bound is claimed to decode to
a word of energy 30.

The [complete result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-gap-cover/run/result.json) contains the histogram. All 4,980,736
boundary indices were visited once; 1,333,742 were eligible. There were
8,981,962 signed integer value reads after checking array hashes and decoding
little-endian uint16 data. The histogram ranges from 30 to 48. Exactly ten
states attain 30; the first is:

| Item | Value |
|---|---|
| Flat index | 164262 |
| Residue index | 8645 |
| Little-endian base-8 residue digits | (5,0,7,0,2,0) |
| Previous coefficient p | -2 |
| h0,h1,h2,h3,h4 | (0,30,57,85,115) |
| Four increments | (30,27,28,30) |

The fixed [protocol](PROTOCOL.md) and [source manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-gap-cover/freeze.json) preceded
execution. The new [process](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-bellman-gap-cover/run/process.json) took 1.175682 seconds including
startup, I/O, hashes and publication, below its 20-second cap. Internal time
was 1.122074 seconds, including 0.048209 seconds for acquisition/hash checks;
these are nested subtotals. The separate new seal cost 0.006025 seconds. There
was no timeout, error, second scan or retry.

The inherited full Bellman wrapper cost 16.775362 seconds, including its
compilation and independent every-state replay. New process plus new seal plus
that inherited wrapper totals 17.957070 seconds; this excludes the old seal
and earlier metric preparation, which remain separately charged in the
[original accounting](../coupled-bellman-potentials/README.md). The new scan
binds those immutable arrays and their earlier full independent replay. Its
additional [independent review](INDEPENDENT_REVIEW.md) passed source/hash checks
and four direct reads at the reported attaining index. It did not repeat the
global scan. All eight new frozen hashes remain unchanged.

The remaining issue is joint path consistency: the four potential inequalities
are necessary, but the surviving boundary states need not support a short
closed trajectory. This finite postprocessing improvement is not an exact
minimum proof or an unrestricted quasipolynomial algorithm.
