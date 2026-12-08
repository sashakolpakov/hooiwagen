# Two-sided continuation on the fixed global graph panel

Reuse exactly the 13 inputs frozen in global_graph_fixtures.json; this is a method comparison on a known panel, not a fresh holdout. Preserve every original result and timeout. The new version first attempts an exact verified modular inverse for square H. If it succeeds, search both H and H inverse through first-track squared energy floor(incumbent/2); map inverse answers back by swapping tracks. Otherwise retain the one-sided exact fallback. Prime and dyadic inversions with unit pivots are supported; failing a pivot only declines the optimization, never certifies noninvertibility for an arbitrary composite modulus.

Use the same 2,000,000 charged-work cap, 10-second internal cap and 12-second external process cap. Charge modular inversion and verification too. Compare completed full shells with preserved independent baseline records, and check every returned word including incomplete incumbents. No original file or result is replaced.

The version includes an independently requested budget-atomicity correction: store an attaining witness immediately with an improved bound, before the next budget check can throw. Tiny-budget sweeps check every returned incumbent. The original global_graph_orbits.py is retained as the frozen first version; global_graph_orbits_v2.py is its correction without the two-sided optimization.
