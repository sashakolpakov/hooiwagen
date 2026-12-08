# Independent review of the fixed threshold-30 readout

The single sealed run and independent checker pass. They exclude every
nonzero word through energy 30, giving **31 <= minimum <= 45** for the original
coupled graph. Its exact minimum remains UNKNOWN. No other threshold or
additional Bellman pass was run.

The producer acquired ten positive anchors in one newly charged scan of
4,980,736 saved-array indices. The checker certified completeness from ten
distinct passing states, 40 direct potential reads, and the preceding sealed
histogram's total of ten states through this threshold. It did not repeat
the full scan. Four additional reads belong to the deliberately corrupted
first-anchor test.

All 20 signed nodes, 140 sign-eligible nonzero actions and 2,240 zero-run
prefixes were checked. No affordable prefix returns to a signed anchor,
so the producer retains no macroedges. All ten positive starts therefore
fail the length-16 twisted closure condition. The independently implemented
one-digit dynamic program agrees: 117 attempted actions, 47 accepted actions,
and 47 finite state-layer entries, with no required terminal. It derives y
by direct nearest-integer minimization and updates the pending checks, rather
than using the producer's centered-d formula or zero-run decomposition.

The checker verifies original input/metric and provenance bindings, all
recorded prefix costs, predecessor and counter identities, and three artifact
corruptions. The full-array gate-state counter is producer instrumentation;
its bounds and accounting identity are checked without claiming an
independent recount. Nontrivial macroedge relaxation, tie handling and the
successful physical-witness branch were not exercised in this run. They
received source review, not new empirical validation.

Read-only postreview recomputed all 18 sealed hashes and the independent
report's result/freeze/source bindings. No producer or checker was rerun.
The wrapper took 1.929148542 seconds, containing a 1.703765250-second worker
process and a 0.115953917-second checker process. The checker's internal time
was 0.043025375 seconds. These nested times are not additive. Source sealing
and the inherited Bellman and gap-cover runs remain separately charged.

Results SHA256:
`8c6d00b724b077ecd907d51993435072f747dcf34d0080ea8ef141652f3356b2`.

Freeze SHA256:
`06ff3fa211ed7ad630cdbb01943e9fba5b1a0d580b06576cc5795d43a5cf0a7b`.

The exclusion relies on exact signed rotation, the complete small anchor
set and explicit finite closure. No theorem yet guarantees such a small
acquired anchor set or affordable acquisition for arbitrary lattice inputs.
The unrestricted quasipolynomial goal is not established by this result.
