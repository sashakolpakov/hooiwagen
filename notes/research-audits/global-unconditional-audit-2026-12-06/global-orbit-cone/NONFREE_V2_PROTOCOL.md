# Integer-tail replay on the known nonprincipal fixture

Post hoc comparison on exactly the NONFREE_PROTOCOL.md input. Reuse its worker
with only solve_prepared replaced by orbit_cone_v2.solve_prepared. One process,
20-second cap, 100,000 nodes. Verify the minimum, whole-shell hash and all search
counters against the frozen original lex result. Record preparation and cone
setup separately. This is a paired implementation comparison, not a holdout.
