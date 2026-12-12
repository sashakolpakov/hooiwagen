# First-orbit completion on two held-out bases

Both selected held-out presentations of the archived degree-512 graph yielded a full orthogonal frame of squared length six in their public coordinates. They are two different presentations of one lattice. The first axes came from the public phase-division computation on the previously selected words of squared lengths 24 and 36. The third holdout had no first-word hit in the original frozen selector and is outside this two-hit completion experiment. [Initial three-case ledger](../../cm-packet-audit/rounded-gs-scramble-holdout/RESULTS.md) · [Public first-axis solver](../../../../code/research-audits/odd-graph-block-distance/phase_division.py) · [Shortest-shell certificate for this lattice](../CERTIFICATE.md)

For each case write \(Z\) for the 512 rotations of the first axis. We verified \(Z^{\mathsf T}GZ=6I\) and computed \(P=6G-(GZ)(GZ)^{\mathsf T}\) in exact arithmetic. We evaluated all 1,024 written unit columns and 523,776 differences \(e_i-e_j\) for \(i<j\), including every losing candidate. Among strictly positive values we chose the lowest cost, breaking ties in favor of columns, then by increasing indices. The vector \(6w-Z(Z^{\mathsf T}Gw)\) has squared length \(6w^{\mathsf T}Pw\) and is orthogonal to the first orbit. A cost-one lift is itself an axis. At higher cost we tried the public phase-division routine, which tests whether the lift is a scalar multiple of an axis. The complete cost histograms are saved in the case records. [Public completion code](../../../../code/research-audits/odd-graph-block-distance/complete_frames.py)

| Holdout suffix | Lowest positive column cost | Lowest positive difference cost | Selected difference, 1-based | Result | Wall time |
|---|---:|---:|---|---|---:|
| 402 | 6, one tie | 1, one tie | \(e_{487}-e_{611}\) | Direct lift of squared length 6 | 9.36 s |
| 403 | 7, three ties | 3, four ties | \(e_{350}-e_{419}\) | Lift of squared length 18. One trial factor gave a nonintegral quotient. The next gave an axis with \(f=1+X^{86}-X^{359}\). | 12.54 s |

Each extra orbit closed at the negative starting vector after 512 rotations. For each case we checked the full integer identity \(F^{\mathsf T}GF=6I_{1024}\) before saving the positive columns of \(F\). Together with their negatives these are the 2,048 shortest vectors. The times are the case totals measured while the two jobs ran concurrently. The completion reads only the public Gram, public integral marking and public first axis. The input fabrication of the marked holdouts was separate.

| Holdout | Public-coordinate frame | SHA-256 of uncompressed NPY | Complete counters |
|---|---|---|---|
| 402 | [full-frame.npy.gz](../../../../code/research-audits/odd-graph-block-distance/fresh-frame-results/20261206512402/full-frame.npy.gz) | af9ff17938343810529706a1824e5a3fc1279845c27af7fcda93d01f38a8f0b5 | [result.json](../../../../code/research-audits/odd-graph-block-distance/fresh-frame-results/20261206512402/result.json) |
| 403 | [full-frame.npy.gz](../../../../code/research-audits/odd-graph-block-distance/fresh-frame-results/20261206512403/full-frame.npy.gz) | 89f60f03b4568d3b8709c161d8d393ae8247aa89e64e7d6602032bec9668ef88 | [result.json](../../../../code/research-audits/odd-graph-block-distance/fresh-frame-results/20261206512403/result.json) |

To repeat either completion, run the public first-axis solver and then invoke the completion script with its full holdout seed, for example \(\texttt{python3 -B complete\_frames.py 20261206512403}\) from the parent directory of this file.
