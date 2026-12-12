# Finite-field phase pairs added no native preimage on six fresh graphs

The native sublattice appeared in the individual-column menus on three of six fresh graphs. Field-phase pairs alone found it on two of those three. The pairs generated **84,787 additional distinct neighbors across the six inputs** and none was native. The four paid raw-column queries per graph gave a verified orthogonal frame on five of six, including two graphs on which every candidate missed the native sublattice. A nonnative frame suffices for the subsequent parent enumeration theorem. The experiment stopped after testing the roots and their span. [Frozen protocol](PROTOCOL.md) · [Full results and query ranks](../../../../code/research-audits/cm-packet-audit/phase-pair-selector/results.json)

| Case | Native occurrences from admitted columns | Native occurrences from phase pairs | Additional pair-only neighbors | Orthogonal frames in four baseline queries | Orthogonal frames in four pair-only queries |
|---|---:|---:|---:|---:|---:|
| Fresh 16, seed …1601 | 0 | 0 | 5,733 | 2 | 0 |
| Fresh 16, seed …1602 | 0 | 0 | 4,502 | 4 | 0 |
| Fresh 16, seed …1603 | 0 | 0 | 5,500 | 0 | 0 |
| Fresh 32, seed …3201 | 3 | 192 | 24,284 | 1 | 0 |
| Fresh 32, seed …3202 | 5 | 630 | 21,002 | 1 | 0 |
| Fresh 32, seed …3203 | 1 | 0 | 23,766 | 1 | 0 |
| Prior 16, prime 3 | 0 | 0 | 3,801 | 4 | 1 |
| Prior 16, prime 11 | 0 | 0 | 3,898 | 4 | 0 |
| Prior 32, prime 3 | 3 | 189 | 22,534 | 1 | 0 |

Each nonzero native count in an entry refers to repeated occurrences of a single neighbor. The first raw, raw-both and admitted single-column menus succeeded on exactly the same inputs. Every native hit was priced in the baseline's first slot. All native pair occurrences already arose from signed rotations. The initial native individual-column energies in the three fresh degree-32 graphs were 12, 6 and 12. No ambient shortestness or odd-code distance was determined for those inputs.

One pair-only query on fresh …1602 returned **960 signed norm-two roots spanning all 32 dimensions** at trial prime 11. This supplies the weaker spanning certificate even though the complete root set is larger than an orthogonal two-frame. The raw-column baseline already succeeded on this case. In total 72 root calls were attempted. The baseline returned 18 orthogonal frames and six empty root sets, with 12 timeouts. The pair-only calls returned one orthogonal frame, the larger spanning root set, 18 empty root sets and 16 timeouts. All timeouts were in degree 32 and all nine public candidate lists completed.

Across both sample groups the selectors made 832 single prime–column probes, rejected membership on 820, and processed 21,088 prime–pair choices. The 126,528 norm-parameter equations yielded 126,783 nonzero phases including 1,024 signed shifts from the constant-zero fallback. Another 52 constant-zero polynomials at other norm parameters were recorded and skipped. Of 86 both-zero outputs, all 86 corresponded to literally zero signed sums. No nonzero integral sum required a p-division on these fixtures. Public generation including LLL took 13.79 summed case seconds. The six sampled units needed no whole-polynomial redraw; one coefficient byte was rejected. Two processes ran in parallel. Procedure-specific timings and failures are in the ledger.

A separate post hoc check enumerated every 1,190,912 literal signed-rotation and trial-prime choice. Its exact neighbor multiplicities matched the frozen monomial subset on every input. For every case and prime, PARI's first factor agreed with lexicographic comparison of ascending-power coefficient vectors, and the degree/discriminant root count agreed with the root ledger. This additional comparison reused the public paired-coordinate model and bypassed the quadratic root selector. [Independent loop](../../../../code/research-audits/cm-packet-audit/phase-pair-selector/monomial_audit.py) · [Counters](../../../../code/research-audits/cm-packet-audit/phase-pair-selector/monomial-audit.json)

The six fresh inputs share the lifted binary code and the historical scramble rule. Fresh odd slopes came from six predefined SHA-256 seeds. These finite controls test whether this candidate rule can select the hidden neighbor and whether the paid alternatives produce spanning roots. They provide neither a population estimate nor a test on certified high-distance graphs. The frozen manifest digest was 644dfbfc10f713d56476cff3c824cf97c8b26f98b4144b5db6ed79b30f81b801. [Manifest](../../../../code/research-audits/cm-packet-audit/phase-pair-selector/manifest.json) · [Phase equations](../ODD_PHASE_PAIR_SELECTOR.md)

A later certificate establishes the three fresh degree-32 parent minima. [Post hoc verification](posthoc/RESULTS.md)
