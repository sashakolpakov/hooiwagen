# Recovering a minimum from folded residue windows

A proper linear or affine space of allowed values at several consecutive Galois conjugates can retain a shortest vector without predicting any particular value. For a rank-one native prime ideal, enough such local restrictions give one exact shortest- or closest-vector problem of integer dimension at most \(2(b-1)\), where \(b\) is the window length. The local spaces may differ at every selected root. Their acquisition is part of the total cost. The construction extends the two-symbol line test. [Projective residue descent](PROJECTIVE_RESIDUE_DESCENT.md)

## The folded lattice and its symbols

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(\sigma(\zeta)=\zeta^5\). Its fixed field is \(F=\mathbb Q(i)\), and its order is \(n/2\). Choose \(2\le b\le n/2\), an odd split prime \(p\), and an order-\(2n\) root \(\omega\bmod p\). Let \(L\) be a projective \(R\)-lattice of rank \(r\) with positive integral energy \(q\) invariant under the root action. Write \(\mu\) for its minimum nonzero energy.

Give \(L^b\) the sum metric and let a scalar \(\alpha\) act on component \(j\) by \(\sigma^{-j}(\alpha)\), starting at \(j=0\). The diagonal signal \(s_f=(f,\ldots,f)\) has energy \(bq(f)\). At \(\mathfrak p_\rho=(p,\zeta-\rho)\), its component symbols in order are
\[
 f\bmod\mathfrak p_\rho L,\quad f\bmod\mathfrak p_{\rho^5}L,\quad
 \ldots,\quad f\bmod\mathfrak p_{\rho^{5^{b-1}}}L.
\]
Indeed, evaluation of the twisted scalar at the indicated component root gives the same scalar value at \(\rho\). This construction uses the original metric in every copy and requires no Galois invariance of \(L\). In any \(K\)-coordinate basis, applying \(\sigma^j\) to component \(j\) untwists the scalar action and identifies the diagonal map with \(\Psi_b(f)=(f,\sigma f,\ldots,\sigma^{b-1}f)\); the metric must be transported along that identification.

The symbols use the actual rank-\(r\) module quotients. For native \(P=(p,\zeta-\omega)\) with the coefficient metric, ordinary evaluation works away from \(\omega\). At \(\omega\), ordinary evaluation vanishes on all of \(P\). An explicit coordinate on \(P/\mathfrak p_\omega P\) is \(f(\widetilde\omega)/p\bmod p\), using the lift \(\widetilde\omega\bmod p^2\) satisfying \(\widetilde\omega^n=-1\). This map sends \(p\) to one and kills \(\mathfrak p_\omega P\). Multiplying the physical word by \(\zeta^a\) scales each symbol by its own component root to the power \(a\). A change of rotation or residue bases must transport each supplied space accordingly. Overlapping windows give no independent-agreement assumption.

Agreement must concern the same physical word in the chosen root coordinates. For example, a covariance matrix of centered residue lifts obtained from short anchors describes those anchors. A small eigenvalue alone does not put an unobserved minimizer in an exact affine subspace over \(\mathbb F_p\). A predictor based on such a fit must specify the modular equations and establish its coverage or pay to try the alternatives. On the other hand, once the equations have been supplied the pricing test works for every word obeying them, regardless of how they were obtained.

## Exact determinant tests at rank one

At distinct base roots prescribe local linear spaces of codimensions \(c_\rho\) in the folded fiber, and put \(c=\sum_\rho c_\rho\). Their simultaneous preimage \(M\) is a full-rank module. Its index inside \(P^b\) is \(p^c\) by CRT, including when physical component sites recur in different windows. HNF constructs this lattice using polynomially many bits in its dimension and \(c\log p\). Its covolume is \(p^{b+c}\), since \(P\) itself has coefficient covolume \(p\).

Given an energy cap \(B>0\), test
\[
                      p^{2(b+c)}>(bB)^{bn}.                 \tag{1}
\]
Take the span \(H\) of the canonical-filtration terms through normalized determinant \(\sqrt{bB}\), in length units. Its normalized determinant is at most this threshold whenever its rank is positive. Equation (1) makes \(H\) proper, hence of field dimension at most \(b-1\). Every affordable signal satisfying the prescribed spaces belongs to \(H\). Otherwise its nonzero image beyond the cutoff has \(n\) independent root rotations of lengths at most \(\sqrt{bB}\). Hadamard gives a rank-one submodule of that normalized determinant or smaller in a quotient whose least normalized determinant is strictly larger. The cutoff is computable by the released canonical-filtration theorem. [Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

For specified affine spaces append a free \(R\) coordinate \(\lambda\) of ordinary coefficient energy. Replace \(w_\rho+U_\rho\) locally by \(y-\lambda w_\rho\in U_\rho\). This retains codimension \(c_\rho\); the signal now has \(\lambda=1\) and energy at most \(bB+1\). The exact sufficient test becomes
\[
                      p^{2(b+c)}>(bB+1)^{(b+1)n}.           \tag{2}
\]
The cutoff has field dimension at most \(b\). Its nonempty section at \(\lambda=1\) has direction dimension at most \(b-1\). The offset modulo the given local direction must be specified. The location of the target within that affine space may be entirely unknown.

## Diagonal rank and original pricing

For \(F\)-independent \(x_1,\ldots,x_t\in K^r\), let \(U\subseteq K^t\) be the row span of their \(r\times t\) coordinate matrix. The row span after folding is \(U_b=\sum_{j=0}^{b-1}\sigma^jU\). If \(U_{j+1}=U_j\), then \(U_j\) is \(\sigma\)-stable. Its unique reduced row echelon basis has entries in \(F\). If this space were proper in \(K^t\), its perpendicular would contain a nonzero column over \(F\), contradicting the assumed independence. Consequently
\[
  \operatorname{rank}_K[\Psi_b(x_1),\ldots,\Psi_b(x_t)]
       \ \ge\ \min(t,\dim_K U+b-1).
\]
In particular the diagonal preimage of a \(K\)-space of dimension \(h<b\) has \(F\)-dimension at most \(h\). Subtraction gives the same direction bound for a nonempty affine preimage.

Intersect the diagonal with the cutoff or its marker-one section by rational linear algebra. Impose the original lattice and all given residue constraints by HNF. The resulting lattice or coset has integer rank at most \(2(b-1)\) under (1) or (2). Exact Euclidean SVP or affine CVP in the original physical metric returns its minimum through \(B\); if a coset contains zero, use SVP for the least nonzero word. An inconsistent system or a minimum above \(B\) excludes all affordable words satisfying the selected windows. The computation prices a global minimum whenever one is covered.

## Arbitrary module rank and menu costs

Suppose each of \(T\) selected module fibers contains a supplied subspace of dimension at most \(k<b\). For a field subspace \(W\) of dimension \(h\), the saturation \(A=L^b\cap W\) has projective quotient in \(L^b\). Its reduction therefore injects with dimension \(h\) at each selected prime. Imposing the local restrictions in \(A\) costs index at least \(p^{T(h-k)_+}\). Packing in dimension \(nh\) gives \(\operatorname{covol}(A)^{2/(nh)}\ge\mu/(nh)\), since its minimum is at least \(\mu\). Thus \(h>k\) is impossible for the cutoff at \(\sqrt{bB}\) if
\[
                   p^{2T}>(nrb^2 B/\mu)^{n(k+1)} .
\]
Here \(h\le br\) and \(h/(h-k)\le k+1\). For affine windows use a marker of coefficient weight \(B\). At \(B\le2\mu\) the enlarged ambient minimum squared is at least \(B/2\), and the signal cap is \((b+1)B\). The local homogeneous dimensions are at most \(k+1\). It suffices that
\[
                 p^{2T}>[2n(br+1)(b+1)]^{n(k+2)} .
\]
The cutoff then has field dimension at most \(k+1\); its marker-one section gives an original affine leaf of integer rank at most \(2k\). Doubling an integral cap reaches the first feasible minimum with \(B\le2\mu\) if the menus cover that minimum. For general \(r\) a single local hyperplane may contain every window with vanishing first field coordinate, leaving \(r-1\) field coordinates unrestricted. The local dimension hypothesis has content.

If at most \(\ell\) spaces are offered per base and some minimum matches \(T\) of these menus, at most \(\binom nT\ell^T\) choices suffice. Each choice pays one filtration at ring rank \(br\) or \(br+1\), the rational and integral intersections, and one exact low-dimensional solve. Amplify probabilistic filtration calls to the desired overall error. At fixed \(r,b\), \(p\ge2^{n/4}\), and \(B\le2\mu\), the all-rank tests need \(T=O((k+2)\log(nrb))\). A quasipolynomial menu of bounded-description spaces at these many correct bases gives a quasipolynomial search after charging its construction. The unrestricted native problem still requires a way to acquire this agreement.

The same filtration bound also permits polylogarithmic window widths if the menus and the number of branches remain quasipolynomial. At ring rank \(N\) the released step bound is \(\exp(O((N^2\log(2n)+N^4)^2))\) times a polynomial in the input bit length. Exact ordinary SVP/CVP costs \(2^{O(d)}\) times polynomial bit work in leaf dimension \(d\). A reported filtration failure must be retried or left unresolved. A zero-dimensional leaf needs only a test of its sole point. When a comparison involves unknown \(\mu\), the algorithm can check the actual field rank after computing the cutoff and skip any oversized branch. Such a skip gives no certificate of emptiness. [Exact Euclidean lattice algorithms](https://doi.org/10.1137/100811970)

### A cut that keeps the original ring action

There is a second outcome when the local dimension \(k\) is greater than or equal to \(b\). The index calculation bounding the homogeneous cutoff rank by \(k\) still holds under the same strict determinant inequality. Let \(Z\) be its diagonal preimage, \(t=\dim_F Z\) and \(d=\dim_K KZ\). If \(t>k\), apply the folded rank inequality to an \(F\)-basis of \(Z\). Its unfolded coordinate matrix has rank \(d\). It follows that \(d+b-1\le k\). For \(k\le b+r-2\), the computable original submodule \(L\cap KZ\) therefore has field rank strictly below \(r\). If \(t\le k\), use the ordinary leaf of dimension at most \(2k\) instead.

For an affine prediction use the direction of the marker-one section. Its diagonal preimage, when nonempty, is \(z_0+Z\). If \(\dim_F Z>k\), the original field span of the affine preimage has rank at most \(1+\dim_K KZ\le k-b+2\). Hence \(k\le b+r-3\) suffices for a strict field-rank cut in this case. Saturation is by rational linear algebra and HNF in the original coordinates. When seeking a global minimum, one may drop the selected window constraints in the lower-rank submodule. It contains every covered minimum, and every nonzero point in it remains an original lattice point. This relaxation does not decide emptiness for a specified affine prediction. Each successful rank-decreasing step can occur at most \(r-1\) times before rank one, and a total bound still has to pay for successful predictions and their acquisition on the descendants.

## An anchored determinant and a degree-64 replay

In the native coefficient metric, take \(b-1\) integral \(F\)-independent anchors \(u_j\). At ordinary windows offer the span of their folded symbols. If \(f\) agrees at \(T\) distinct ordinary bases, their prime ideals divide the integral determinant \(D\) with columns \(\Psi_b(u_j),\Psi_b(f)\). Column Hadamard and arithmetic-geometric mean over the embeddings give
\[
                     |N_{K/\mathbb Q}D|^2
                 \le \bigl(b^b B\textstyle\prod_j q(u_j)\bigr)^n .
\]
Indeed the mean squared column length over all embeddings is \(bq(u)\). When \(p^{2T}\) exceeds the right side, \(D=0\). The diagonal rank inequality then puts \(f\) in the Gaussian span of the anchors. This proof allows direct pricing of that saturated span intersected with \(P\).

For \(n=64,p=92801,\omega=77597\), the replay takes the ten shortest rows of an exact \(\delta=.75\) LLL basis and prices single-anchor and two-anchor spans. The first improvement uses rows 24 and 47, both of energy five. Fourteen charts and 56 sphere nodes give energy four. Testing all 341,504 nonzero signed words of squared norm at most three certifies global optimality. All 61 ordinary windows agree, and 23 ordinary bases already pass the determinant test. The replay verifies 23 independent modular checks on the rank-192 product. It executes direct Gaussian-span pricing. The winning word is the negative sum of the two anchors, and direct \(\delta=.99\) LLL on the original HNF also finds energy four. The selected prime was the 38th tried; no canonical filtration was run in this experiment. [Reproduce the anchored search and independent lower bound](experiments/folded_anchor_windows.py)
