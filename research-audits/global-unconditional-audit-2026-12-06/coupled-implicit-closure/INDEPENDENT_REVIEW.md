# Independent review of the full-cap rank stream

The single sealed threshold-44 run passed independent verification and
returned **UNKNOWN, 34 <= minimum <= 45**. It supplies a complete monotone
rank certificate for the acquired graph, but leaves a large candidate set.
No closure DP, new shortest vector, or stronger lower bound was claimed.

The independent C++ checker used explicit nearest-y minimization rather
than the producer's centered-cost expression. It directly checked all
19,922,944 potential entries against the entire positive-anchor bitset,
all 4,980,736 dense rank entries and sentinels, and every regenerated edge.
The original-coordinate energy-45 word and prior lower bound 34 were
rebound to their saved input and independent certificates.

There are 1,329,427 positive anchors and 2,139,655 signed vertices. The
complete action schedule has 23,929,686 actions. Both implementations
agree on 55,867,572 processed prefixes, 23,892,528 first over-cap cuts,
37,158 full-length actions, and 327,007,404 safely omitted suffix entries.
Thus processed plus omitted entries equal the entire 382,874,976-prefix
literal schedule. No action was omitted merely because its first step
was too expensive. The cutoff proof uses nonnegative subsequent costs.

All 26,595,698 retained edges obey the supplied rank inequality. Of these,
25,058,494 have equal endpoint ranks. The checker found 130,995 distinct
rank values and one rank fiber containing an internal edge. It did not
recompute SCC maximality. Rank equality with negation alone retains
2,008,673 vertices; requiring an internal edge removes 12, leaving
2,008,661 vertices, including 1,250,692 positive anchors. The sufficient
empty-survivor condition therefore fails. These survivors are candidates,
not a claim that any of them realizes a through-44 lattice word.

The three local corruption checks rejected a changed anchor bit, a
sentinel rank at a signed vertex, and an inconsistent cutoff counter.
They used four additional potential reads; no second edge traversal was
performed. Nontrivial rank fibers, internal edges, and full-cap cutoff
accounting were exercised. The empty-survivor/exact-45 branch and the
budget, timeout, allocation-failure and interrupted-artifact branches
were not exercised. No per-start closure solver was part of this run.

The wrapper took 8.370310375 seconds, including compilation and checking.
The producer worker process took 4.402033625 seconds; its C++ core took
1.961784458 seconds. Independent checking took 3.796211917 seconds
internally and 3.868067208 seconds including process startup; its C++
stream took 2.300860 seconds. The separate seal took 0.059182708 seconds.
These are nested timings, not quantities to add indiscriminately.
Earlier preparation, Bellman passes and exclusion stages remain charged
separately. The producer's declared graph buffers total 132,038,880 bytes,
below the fixed 192-MiB ceiling; this is not an RSS measurement. Its
DFS/stack maxima are retained as producer instrumentation.

Read-only postreview recomputed all 41 frozen hashes, all 15 initial
artifact-inventory hashes, and all 23 final-inventory hashes. Result and
independent-report bindings match. No producer, independent checker,
potential-value scan, edge traversal, old main, or Bellman pass was rerun.
The result SHA256 is
`87cac3a99e25bead8133113eca4c38188720ed335d803a4e05d74e8300048e22`;
the manifest SHA256 is
`f1826e4e9e39d0ee844bf47c949e4619919ee73c1034c2271b80ad106816171e`.

This checks a bounded-storage certificate operation. It gives neither a
uniform bound on the surviving rank fiber nor a complete solution of this
benchmark, and does not establish unrestricted quasipolynomial exact SVP.
