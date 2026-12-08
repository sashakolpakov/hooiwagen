# Exact marked-orbit cone experiment

Frozen before execution. Compare ordinary exact LDL enumeration against scalar
orbit-cone pruning. Use only exact LLL and a basis-column incumbent, never a
shortest-vector oracle to supply the bound. Verify basis and transported action.

Panel: rank-one coefficient metrics I+F^T F at degrees 2,4,8,16, with seeded
integer negacyclic filters; two-track graphs at degrees 2,4,8 with moduli 8 and
16 and seeded dense slopes. Seed 20261206. Scramble each by twelve seeded
integral shears before LLL. These are selected correctness/performance fixtures,
not coverage of every metric or module class. The algorithm has no such promise.

Each enumeration gets 100,000 nodes and a 20-second process cap. Preserve every
failure and timeout; compare complete shells on jointly completed cases. Record
preparation separately. The variant may be slower. No quasipolynomial or quantum
runtime claim is made.

The three modes are `none`, `coordinate`, and `lex`. Coordinate mode uses weak
maximal-last-coordinate inequalities, then lexicographic tie breaking at each
leaf; lex mode uses a finite-ball injective integer separator and strict
inequalities. Both expand accepted minimum representatives to their full scalar
orbits. The two modes must reconstruct the baseline's complete shell. Every run
performs its own verified LLL preprocessing and reports it separately. A process
cap includes preprocessing, cone setup, search and shell reconstruction.
Implementation and fixture hashes are saved before the first panel run. A
separate identity-Gram smoke test at degrees two and four checks all three modes;
it is not part of the frozen performance panel. No balanced separator is tested.
