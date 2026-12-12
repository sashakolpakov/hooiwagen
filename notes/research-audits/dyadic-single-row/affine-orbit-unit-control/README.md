# A free unary control for the affine-orbit selector

In every dyadic degree \(n\ge16\) there is an explicit integral invariant Gram on \(R_n=\mathbb Z[X]/(X^n+1)\) for which the selector returns **100**, while the true squared minimum is **90**. The input is in its ordinary power basis. Exact Gram-LLL with \(\delta=3/4\) leaves that basis fixed. The orbit anchors of all its columns generate the whole lattice. [Selector protocol](../affine-orbit-pilot/protocol.md)

At degree 16 set
\[
  (c_0,\ldots,c_7)=(100,4,-42,20,15,-23,19,40),\qquad
  c_8=0,\qquad c_{16-j}=-c_j\quad(1\le j\le7).
\]
Use \(G_{ij}=c_{|i-j|}\) for \(0\le i,j<16\), with the usual negacyclic rotation as the mark. Equivalently the trace-metric multiplier is \(h=c_0+\sum_{j=1}^7 c_j(X^j+X^{-j})\). All pivots in the exact factorization \(G=L\operatorname{diag}(d_i)L^{\mathsf T}\) are positive. The largest \(|L_{ij}|\) below the diagonal is less than \(0.473\), and even the smallest **bare** successive pivot ratio \(d_i/d_{i-1}\) exceeds \(0.776\). Consequently every size-reduction and Lovász test is strict in the required direction. The replay records the exact rational extrema. [Exact output](../../../../code/research-audits/dyadic-single-row/affine-orbit-unit-control/check.out)

Every column has grade 100. The signed pair grades are \(200\pm2c_{|i-j|}\), with minimum 116. But
\[
                     w=1+X^2-X^6+X^{10}+X^{12}
\]
has grade 90. The complete closed ball through 90 consists of zero and the 32 signed rotations of \(w\). To check completeness, the program enumerates the suffixes in the exact triangular form, using rational arithmetic and integer square roots for both inclusive endpoints. It compares the entire returned set to the named orbit and recomputes every returned energy in \(G\).

For \(n=16e\), replace \(X\) in \(h\) and \(w\) by \(X^e\). The coefficient positions split into \(e\) orthogonal copies of the base lattice according to the exponent modulo \(e\). In the **standard interleaved power order**, each base pivot appears \(e\) times in succession. Gram–Schmidt coefficients vanish across different blocks and equal the base coefficients within a block. Even when consecutive positions belong to different blocks the bare pivot ratio suffices for the Lovász condition. Cross-block pairs have grade 200. At grade 90 exactly one block can be occupied, so the full first shell has \(32e=2n\) words, again one signed rotation orbit. Degree 32 is checked separately in the standard order by exact enumeration.

Every basis column is a monomial. The signed column orbits have a single key after deduplication, and its orbit matrix is a signed permutation of the coordinate axes with the same Gram \(G\). Hence all raw targets lie in the zero coset of the retained anchor lattice. Ordinary CVP on that coset returns zero, as does exact-arithmetic nearest-plane correction on these lattice targets. **Every shortest vector also lies in this zero coset.** If zero is excluded, solving the resulting coset minimum is exactly the original SVP. The implemented selector discards zero residuals, so its best remaining witness has grade 100. In degree 32 all 1,024 corrections return zero. This is a counterexample to the specified deterministic selector on free unary inputs; it gives no running-time lower bound for other SVP algorithms.

Reproduce from this directory with standard Python.

~~~sh
python3 -B check.py > /tmp/affine-orbit-unit-control.out
diff -u check.out /tmp/affine-orbit-unit-control.out
~~~

The program visited 867 triangular-enumeration nodes in degree 16 and 4,501 in degree 32. It ran in 0.27 seconds on the recorded run. The Gram was found by a numerical search and then verified with the exact checks above. [Standalone verification](../../../../code/research-audits/dyadic-single-row/affine-orbit-unit-control/check.py)
