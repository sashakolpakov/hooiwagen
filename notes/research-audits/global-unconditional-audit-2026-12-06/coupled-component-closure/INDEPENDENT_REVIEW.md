# Independent post-run component review

The single frozen threshold-33 run passed and establishes
**34 <= minimum <= 45** for the bound original coupled graph. The
mathematical result remains `UNKNOWN`; threshold 34 and every larger
threshold were declined by the fixed one-million-prefix gate.

The independent checker validated all 3,585 anchors by 14,340 direct
scalar reads and the previously sealed complete histogram. Four extra
reads exercised the anchor corruption control. It hashed the four
current source arrays against their frozen inventory, without a second
numeric full-array scan. It reconstructed all 57,360 signed actions and
917,760 zero-run prefixes using the explicit nearest-y recurrence, and
matched the complete edge stream and prefix digest.

The resulting graph has 7,168 vertices and 1,032 retained edges. The
producer's iterative Kosaraju partition agreed with a separate iterative
Tarjan computation. Node and edge negation involutions, all partner
edges, the component proof-tree conditions and the condensation order
were checked. There are 1,024 distinct condensation arcs; parallel
macroedges account for the difference from the edge count.

Every strongly connected component is a singleton, with no self-loop.
There is also no self-negative vertex. Consequently no cyclic,
negation-invariant component survives. This excludes every possible
path from a start to its negation and proves the threshold exclusion
without any length/cost DP. This is a complete necessary-condition
certificate, not an inference from failing to find a path.

No local DP, closure table, macroedge offer or new witness was produced.
The newly written component-local one-digit checker, nontrivial proof
trees, self-negative cyclic-singleton case, successful witness branch,
and budget/timeout branches were therefore not dynamically exercised.
Their source review remains distinct from the completed checks. The
three executed corruptions altered an anchor scalar, a component label,
and an edge-negation partner; each was rejected.

The wrapper took 11.332503458 seconds. Producer core acquisition/readout
time was 5.020764541 seconds; worker internal time was 5.023011 seconds.
Independent checking took 6.082006459 seconds
internally and 6.156001625 seconds including its process startup.
All fresh acquisition, graph, component and artifact costs remain
charged in addition to earlier frozen runs.

Read-only postreview recomputed all 33 frozen source/dependency hashes
and all four artifact-inventory hashes, and verified result/checker
bindings. No producer, checker, old main, graph scan or Bellman pass was
rerun. The result hash is
`51394fbd71fe2ade6579df645bcfb2f8cd4e3b2b3b6f9dc47ed72b055f11b1ff`;
the manifest hash is
`8aaaecbc4ea332be9cd170cd349b0a191b15dfea4152090121f2d7c00893291c`.

This finite improvement does not bound the state acquisition or surviving
components on arbitrary inputs, and does not establish unrestricted
quasipolynomial exact SVP.
