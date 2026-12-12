# A small-minor certificate for the frozen degree-512 Gram

The December 6, 2026 public fixture has degree 512, ordinary dimension 1,024, and seed 2026120651201. The verifier hashes the decompressed public Gram, undoes the archived ordinary unimodular shears, and checks the entire resulting matrix
\[
G_{\rm native}=\begin{pmatrix}(I+F^TF)/6 & F^T\\ F&6I\end{pmatrix}.
\]
Here \(F\) is multiplication by the recovered polynomial \(f\) in the negacyclic coefficient basis. Thus the physical lattice consists of numerator pairs \((x,y)\) with \(y=fx\pmod6\) and energy \((\|x\|^2+\|y\|^2)/6\). The verifier uses the shears as a certificate of this chart. [Frozen protocol](../cm-packet-audit/odd-graph-512-lll/PROTOCOL.md) · [Independent verifier](../../../code/research-audits/odd-graph-block-distance/partition_minors.py)

**The binary restriction.** Modulo two the recovered slope is the public degree-16 seed evaluated at \(X^{32}\); enumeration of its 65,535 nonzero inputs gives binary Hamming distance eight. Group the two numerator tracks by coefficient index modulo 16. Each such site is the union of two independent degree-16 binary seed positions (coefficient indices modulo 32). If the binary residue is nonzero at a site, that site contributes at least eight to squared coefficient length and occupies at most two track-blocks. At a binary-zero site, each occupied track-block contains a nonzero even integer and contributes at least four. Hence energy at most six implies at most nine occupied track-blocks.

**The odd restriction.** Set \(Y=X^{16}\). Over \(\mathbb F_3\) the two factors of \(Y^{32}+1\) are \(Y^{16}\pm Y^8+2\), each irreducible of degree 16. In either field factor let \(\eta\) denote the residue of \(Y\). Express the odd slope as \(\sum_{j=0}^{15} X^j f_j(Y)\). Its matrix over this field has entry \(f_{(i-j)\bmod16}(\eta)\) at row \(i\), column \(j\), multiplied by \(\eta\) when \(i<j\). The verifier constructs this matrix separately for the slope and its polynomial inverse.

Suppose a nonzero odd word used at most nine track-blocks and project to a factor where it survives. Both tracks there are nonzero because the slope is invertible. Take the cheaper input track; use the inverse slope for the reverse direction. If its support has size \(b\), then \(1\le b\le4\). Multiplication by \(X\) rotates both supports by one site with a nonzero factor on wrap, so one representative of each input-support rotation orbit suffices. Partition the 16 output rows into groups of sizes 5, 5, 6. For each input support of size \(b\), certify full rank for its restriction to every choice of \(b\) rows from any single group. The number of zero output sites is then at most \(3(b-1)\). Thus at least \(b+16-3(b-1)>9\) track-blocks survive in this factor, contradicting the assumption.

| Input support size | Rotation orbits | Certified minors over both factors and directions |
|---|---:|---:|
| 1 | 1 | 64 |
| 2 | 8 | 1,120 |
| 3 | 35 | 5,600 |
| 4 | 116 | 11,600 |

All 18,384 minors were nonsingular. The run took 1.26 seconds with Python, NumPy and python-flint. Therefore every word of squared energy at most six has both numerators divisible by three. After division by three their squared coefficient length is at most four. Their binary residue is still in the binary graph and must vanish by distance eight. The only nonzero possibilities are the numerators \(\pm6e_j\) on the two tracks: the complete first shell has squared length six and cardinality 2,048. This statement concerns the single frozen Gram; it gives no success proportion for hidden-chart recovery.

For the independent 16-column alternative, group the 32 track-blocks into eight tetrads indexed by \(j<8\), with partners at indices \(j,j+8,j+16,j+24\). XOR by 8, 16 or 24 gives the three disjoint perfect matchings inside each tetrad and commutes with simultaneous cyclic rotations. A nine-subset contains two elements of a tetrad. In the matching pairing them it occupies at most eight pairs and hence extends to a union of eight complete pairs. There are 38,470 distinct such unions and 3,220 rotation orbits. [Cover generator](../../../code/research-audits/odd-graph-block-distance/cover.py) · [Representatives](../../../code/research-audits/odd-graph-block-distance/masks.hex)
