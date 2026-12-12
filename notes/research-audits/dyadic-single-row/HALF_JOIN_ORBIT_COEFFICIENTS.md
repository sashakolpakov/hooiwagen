# Signed-orbit theta coefficients across a native half-cut

Alexander Kolpakov

Let the parent conductor degree be dyadic \(n\ge2\). Split even and odd coefficient positions into two copies of the same space, with orthogonal, identical integral squared costs \(q\). The signed shift is \(J(u,v)=(Yv,u)\), where \(Y\) has order \(n\) and \(Y^{n/2}=-1\). The signed scalar actions are free on nonzero physical words. This includes any full coefficient submodule of fixed ring rank with its coefficient norm. For a general Gram the displayed orthogonality and identical arm metrics are hypotheses.

Let \(P\) be the projection of the parent lattice onto either arm, and \(A\) its intersection with a pure arm. Equivariance makes both arm projections equal and both pure lattices equal. A parent word is exactly a pair with \([v]=\eta[u]\) in \(G=P/A\), for an additive automorphism \(\eta\). Indeed the relation induces an isomorphism after quotienting the two kernels. Applying \(J\) shows \(\eta Y\eta=1\), hence \(\eta^2=Y^{-1}\) and \(\eta^n=-1\). The lattices and the induced map follow by integer normal forms.

### Exact division before reducing the coefficients

For \(s\in G\), let \(T_s(Z)=\sum_{u\in P,\,[u]=s} Z^{q(u)}\). Write \(C_A=(T_0-1)/n\), the positive child orbit series. For each nonzero \(\eta\)-orbit choose one label \(s\), and let \(d\) be its orbit length. Since \(T_{Ys}=T_s\), its exact contribution to the ordinary parent theta series is \(dT_sT_{\eta s}\). If \(d\) is even, its \(Y\)-orbit has length \(d/2\), so each coefficient of \(T_s\) and \(T_{\eta s}\) is divisible by \(h_s=2n/d\). The stabilizer of the label acts freely on its physical coset. If \(d=1\), each coefficient is divisible by \(n\).

The positive parent orbit series satisfies the following identity over the integers.
\[
 \frac{\Theta_L-1}{2n}
 =C_A+\frac n2 C_A^2
  +\sum_{s\ne0:\,\eta s=s}\frac n2 (T_s/n)^2
  +\sum_{O:\,d\ge2}h_s\,(T_s/h_s)(T_{\eta s}/h_s).
\]
Products are ordinary graded convolutions. Reduction modulo \(2^a\) discards each even-length label orbit with \(v_2(h_s)\ge a\), and the two terms with multiplier \(n/2\) if \(v_2(n/2)\ge a\). These coefficientwise assertions apply to shells and punctured prefixes. The formula includes degree two, where \(n/2=1\).

For \(n\ge4\), modulo two only \(C_A\) and the terms \(T_sT_{\eta s}\) with \(d=2n\) survive. A label has \(d=2n\) exactly when \(2s\ne0\), since \(\eta^n=-1\) and every proper divisor of \(2n\) divides \(n\). In particular, **if \(2P\subseteq A\), every positive parent coefficient equals the corresponding pure-child orbit coefficient modulo two**, independent of the order of \(G\). At a split odd prime all nonzero labels survive this test. The earlier prime-specific join identifies matching child orbits at the first grade. A separate row-symmetry test pairs entire source orbits using a larger group of isometries. [Split-prime half join](../../PINNED_ORBIT_STATE_PREPARATION.md) · [Row-symmetry cancellation](../../SPLIT_CHECK_ORBIT_SYMMETRY.md)

### Cost on a detected chain

Follow just the pure child while the degree is at least four and \(2P\subseteq A\) passes. In written coefficient coordinates each pure child is obtained by setting physical coordinates to zero in the original lattice, so it can be computed afresh with polynomial-bit normal forms. Suppose the first remaining lattice \(K\) has ordinary dimension \(d_0\) and the cutoff satisfies \(T\le C\mu(L)\) for a fixed \(C\ge1\), where \(\mu\) denotes squared minimum. Then \(T\le C\mu(K)\). Put \(h=\lfloor2\sqrt C\rfloor+1\). No two points through \(T\) lie in one class modulo \(hK\), since their distance would be at least \(h\sqrt{\mu(K)}>2\sqrt T\). One exact affine closest-vector calculation per class thus finds every such point. Remove the origin, count in the requested grade or prefix and divide by the leaf rotation order. The total cost is \(2^{O_C(d_0)}\operatorname{poly}(\text{input bits})\), including empty classes. This computes the original bit in quasipolynomial time if \(d_0=O(\log^2(\text{input length}))\). The numerical cutoff does not enter the exponent. [Rational-Gram CVP costs](PHYSICAL_GLUE_TREE_COST.md)

### An occupied first shell with zero bit

Let \(S=\mathbb Z[Y]/(Y^{n/2}+1)\), \(P=S^2\) in the coefficient norm, \(A=2P\), and take
\[
 \eta=\begin{pmatrix}0&1\\Y^{-1}&0\end{pmatrix}\pmod{2P}.
\]
This gives a full native ring-rank-two parent as above. Every nonzero pure word costs at least four. A mixed word costs at least two. Taking \(u\) a signed coordinate axis and \(v\) either signed axis at its prescribed site attains two. These are all the minima. There are \(2n\) choices for \(u\) and two for \(v\), hence exactly two parent orbits. For every dyadic \(n\ge4\) the entire normalized positive prefix through three vanishes. Computing the bit exactly therefore supplies no witness on this first shell. The existing randomized reductions to a parity oracle change its input by adding a new congruence, whose glue is separately charged. [Parity-oracle reduction](../../ONE_PLACE_ORBIT_PARITY.md)
