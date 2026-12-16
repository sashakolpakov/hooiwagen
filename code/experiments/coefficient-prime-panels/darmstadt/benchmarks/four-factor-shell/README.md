# Four-factor shell in the official rank-128 ideal

The benchmark concerns the full-rank subideal \(J\) of the Darmstadt seed-zero coefficient ideal \(I\) at conductor 256. Its squared minimum is **8,757,825**. Its **256 signed firsts** are the rotations and negatives of the supplied vector \(x\). The index \([I:J]\) is 47,912,896,366,045,769,656,633,601. The ambient minimum remains open.

The completed search covered 170 terminal triples. Earlier searches and certificates covered 154, comprising 123 angular exclusions, 29 ordinary searches and two strengthened angular searches. The last 16 split into 316 disjoint classes. Their 67,602,990,587 nodes took 2,415.63 kernel CPU seconds. All 79 terminal leaves were priced in the original coefficient metric. They gave zero and 78 members of the displayed orbit. This timing covers the last 16 triples. The portable verifier below uses a weaker angular inequality and a separate search. The recorded portable timings cover two partial traversals.

## Reproduction

Use Python 3 with python-flint (tested with 0.9.0), and a C++17 compiler supporting 128-bit integer arithmetic. In this directory run

```sh
c++ -std=c++17 -O3 tree.cpp -o tree
python3 verify.py
python3 verify.py stripe --free 102
python3 verify.py planted --free 96
```

The first Python command reads the 44,843-byte fixture and checks the organizer HNF digest, two defining evaluations, both lattice indices, all signed anchor rotations, the ordinary Gram inequality, every coordinate bound and the angular bound. The stripe fixes the last 26 coordinates to zero. The planted test fixes the last 32 coordinates to the nonzero suffix of a passing, sign-normalized anchor rotation. Each run prices every leaf in physical coordinates and checks both modular evaluations on each through-cap nonzero word. The standalone setup took 2.81 CPU seconds. The zero-suffix stripe visited **4,530,791 nodes** and returned 62 leaves in 0.256 kernel CPU seconds (13.27 seconds wall including setup and physical checks). The planted suffix visited 594 nodes and returned its one positive leaf in 0.017 kernel CPU seconds (10.13 seconds wall overall). Both searches exhausted their stated partitions. Timing includes no full second traversal. A preliminary sizing sweep tried zero suffixes with between 70 and 124 free coordinates under a 1.6-million-node limit before selecting the measured 102-coordinate stripe.

The independent full reconstruction command is `python3 verify.py full`. It visits both integral triangles without a time or node limit, checks all physical leaves, restores signed rotations and requires equality with the displayed orbit. It can be expensive. The partial runs give no estimate of its total cost. The optional `--node-limit N` stops with exit code 2 and a partial receipt when exhausted. The verifier requires Python assertions.

## Certificate

Work in the ring \(R=\mathbb Z[X]/(X^{128}+1)\) with its coefficient inner product. The fixture records both roots and moduli. Constants give a surjection onto the product of the two residue rings because the moduli are coprime. The integer row basis \(B\) lies in both evaluation kernels and its absolute determinant equals the product of the moduli. These checks establish equality with their intersection. Signed multiplication by \(X\) has a unimodular coordinate matrix on \(B\). The rotations of \(x\) have relative determinant \(257^2\cdot149249\cdot8784641\) in \(J\). The two evaluations at 37 and 54 modulo 257 vanish on \(xR\) and have rank two on \(J\). Thus the 257-primary quotient is a two-dimensional vector space. Its 260 subspaces include both endpoints. Each other prime contributes two subgroups. All 1,040 intermediate lattices inherit the shell, and exactly 16 of them are ring ideals since the 257 action has two distinct eigenlines.

For integer row coordinates \(c\), let \(y=cB\), \(G=BB^t\), and \(Q=8{,}757{,}825\). For the supplied integer upper triangle \(T\), scale \(S=2^{18}\) and strictly positive weights \(w_i\), the checker proves
\[
 T^t\operatorname{diag}(w)T < S^2G.
\]
It computes the characteristic polynomial of the symmetric difference on the left minus the right. All coefficients are strictly positive, so all of its real eigenvalues are negative. The bounds \(|c_i|\le\lfloor\sqrt{Q(G^{-1})_{ii}}\rfloor\) follow by Cauchy–Schwarz in \(G\). Hence the first triangular budget is \(QS^2\).

Let \(l_i\) be column \(i\) of \(B^{-1}T^t/S\), and let \(v_i\) be the nonnegative angular weights. At each of the 128 complex roots \(t\) of \(X^{128}+1\), set
\[
 e_t=\frac{1}{128}\sum_i v_i |l_i(t)|^2,\qquad h_t=|y(t)|^2.
\]
The mean over the 128 rotations of the angular cost \(\sum_i v_i\langle l_i,y\rangle^2\) is \(\operatorname{mean}_t(e_th_t)\) by Fourier orthogonality. The checker forms the numerator of \(e\) by exact negacyclic polynomial arithmetic, then evaluates all true frequencies with complex balls. For \(\lambda=4668722726/4294967296\), they certify \(\lambda>e_t\) everywhere. Every nonzero \(y\in J\) generates a principal subideal of \(J\), so \(|N(y)|\ge|\det B|\). The geometric mean of \(h_t\) is at least \(|\det B|^{1/64}\), and its arithmetic mean equals the squared coefficient norm of \(y\). Arithmetic–geometric mean gives an orientation of every through-cap word with angular cost at most
\[
 A=\lambda Q-|\det B|^{1/64}
              \Bigl(\prod_t(\lambda-e_t)\Bigr)^{1/128}
   =8{,}879{,}020.01105855\ldots .
\]
The reader rounds \(S^2A\) up to **610,161,609,088,416,528** and sign-normalizes the last nonzero coordinate. Its second triangle uses the same \(T\) and the weights \(v_i\). The C++ reader visits every integer meeting both budgets and the coordinate bounds, testing squared inequalities down to the chosen suffix or leaf. One accepted orientation suffices because both squared length and membership in \(J\) are rotation invariant.

The portable proof uses only the determinant norm lower bound. Its angular budget works independently of the stronger number-field class and orientation proofs that reduced the work of the completed search.
