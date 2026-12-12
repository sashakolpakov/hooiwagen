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

For \(n=64,p=92801,\omega=77597\), the replay takes the ten shortest rows of an exact \(\delta=.75\) LLL basis and prices single-anchor and two-anchor spans. The first improvement uses rows 24 and 47, both of energy five. Fourteen charts and 56 sphere nodes give energy four. Testing all 341,504 nonzero signed words of squared norm at most three certifies global optimality. All 61 ordinary windows agree, and 23 ordinary bases already pass the determinant test. The replay verifies 23 independent modular checks on the rank-192 product. It executes direct Gaussian-span pricing. The winning word is the negative sum of the two anchors, and direct \(\delta=.99\) LLL on the original HNF also finds energy four. The selected prime was the 38th tried; no canonical filtration was run in this experiment. [Reproduce the anchored search and independent lower bound](../code/experiments/folded_anchor_windows.py)

## Classical interpolation with erroneous windows

Consider the rank-one native coefficient lattice. At \(m\) distinct ordinary bases supply affine predictions in \(\mathbb F_p^b\). For a list at one base, take the linear span of the marker lifts \((v,1)\) of all offered points or affine spaces there. Write \(S_i\subseteq\mathbb F_p^a\) for this span, \(a=b+1\), and \(d_i=\dim S_i\). Count agreement against the original predictions. The linear span may accept additional points. All component symbols used here are ordinary evaluations, so one may discard any base whose window encounters the native exceptional root before counting \(m,t,d_i\).

To price every nonzero word of energy through \(B\) matching at least \(t\) predictions, form the coefficient lattice
\[
  \mathcal D=\{c\in R^a:c(\rho_i)\in S_i^\perp\text{ for every supplied base }i\}.
\]
It has integer dimension \(an\) and covolume \(p^{\sum_i d_i}\) by CRT. HNF constructs it directly. For any nonzero \(c\in\mathcal D\), define
\[
  \delta_c(x)=c_*+\sum_{j=0}^{b-1}c_j\sigma^j x.
\]
Each agreeing base forces divisibility of \(\delta_c(x)\) by its prime ideal. At every embedding apply Cauchy–Schwarz to the coefficient and marker-signal columns, then take the geometric mean over embeddings of each column norm separately. Parseval in the coefficient metric gives
\[
   |N\delta_c(x)|^2\le[(bB+1)\|c\|_2^2]^n .
\]
Hence the exact integer test \(p^{2t}>[(bB+1)\|c\|_2^2]^n\) puts every qualifying word in the affine equation \(\delta_c(x)=0\). If only the constant coefficient is nonzero, the qualifying set is empty. Otherwise the vector Moore bound makes the solution space empty or an affine \(F\)-space of dimension at most \(b-1\). A failed strict test leaves the interpolation certificate unresolved.

**Cost of finding the equation.** For a block size \(k\ge2\) dividing \(an\), slide reduction with tolerance one gives a nonzero \(c\) of length at most
\[
   (2k)^{(an-1)/(2(k-1))}\,p^{\sum_i d_i/(an)}.
\]
This uses the Hermite constant bound \(\gamma_k\le k\) in Theorem 2.1, equation (2.1). The algorithm makes polynomially many exact SVP calls of dimension at most \(k\), giving bit cost \(2^{O(k\log(2k))}\operatorname{poly}(S)\) for expanded input size \(S\). [Li and Nguyen, Theorem 2.1 and Algorithm 1](https://doi.org/10.1112/S1461157014000333)

For \(p\ge2^{n/4}\), suppose \(t-\sum_i d_i/a\ge\epsilon n\) with \(0<\epsilon\le1\). Take the first dyadic \(k\ge128(a/\epsilon)^2\). When \(k\le n\), it divides \(an\), and the logarithm base two of the slide factor is at most \(\epsilon n/16\). If \(\tfrac12\log_2(bB+1)\le\epsilon\log_2(p)/2\), the strict norm test follows. This cap condition holds eventually for polynomial native \(B\), polylogarithmic \(b,1/\epsilon\) in \(n\), and also throughout first-minimum doubling for these parameters. Indeed pigeonholing coefficient tuples in \(\{0,\ldots,\lfloor p^{1/n}\rfloor\}^n\) gives \(\mu(P)\le n p^{2/n}\), and doubling reaches \(B\le2\mu(P)\). For arbitrary larger caps use the stated finite test. When \(n<k\), use the agreement procedure below directly in the original integer dimension \(n\).

**Pricing agreement inside the leaf.** Parameterize its intersection with \(P\) by \(x=x_0+Dz\), \(z\in\mathbb Z^s\), \(s\le2(b-1)\). HNF detects an empty intersection. Each original offered space now gives a system of affine equations on \(z\bmod p\). From the list of all scalar equations, enumerate subsets of at most \(s\) independent normals, including the empty subset. For each resulting affine intersection over \(\mathbb F_p\), count the bases where it lies in at least one offered space. Retain intersections passing the required count. For each, lift its congruences by HNF and minimize the original energy by exact affine CVP, using SVP when the coset contains zero and a nonzero output is required.

For any qualifying \(z\), choose one satisfied offer at each agreeing base. A basis of the normals of their combined equations defines exactly their intersection because their affine offsets agree at \(z\). That basis appears in the enumeration. Conversely every retained intersection guarantees at least \(t\) agreements on all its points. With \(M\) written scalar equations the cost is \((M+1)^{O(s)}2^{O(s)}\operatorname{poly}(S)\). The resulting deterministic total is polynomial at fixed \(b,\epsilon\), and quasipolynomial when \(b,1/\epsilon\) are polylogarithmic under the cap condition. It includes exact agreement testing and leaves the construction of qualifying predictions to be charged separately.

The [finite interpolation replay](../code/experiments/folded_window_interpolation.py) checks the strict norm inequality on actual LLL output. It returns an unresolved result when none of the reduced rows passes. Its default degree-eight case uses the foreign affine origin X and the direction Q(i), with p=65537 and ω=4. After one of six offsets is corrupted, the decoder recovers just X−4 at cap 17. A separate enumeration of 384,672 nonzero words confirms both the agreement result and the original minimum. This example has an elementary short relation from the small integer representative of ω. The cap-16 check with two corrupted offsets certifies an empty result. At cap 17 with three corruptions the implemented certificate is inconclusive.

To repeat the error test on the degree-64 input, use the two rows selected by the anchored search above. This second run reuses those anchors. Of 62 ordinary width-two windows one offset is deliberately changed. The decoder sees the predictions and the threshold of 61 matches. A length-squared 458 interpolation row passes the strict test. The resulting two-dimensional affine search takes 19 nodes and recovers one qualifying word of squared norm four. Python with python-flint can run both replays from the repository root.

```sh
python3 experiments/folded_anchor_windows.py
python3 experiments/folded_window_interpolation.py
python3 experiments/folded_window_interpolation.py --n 64 --p 92801 --omega 77597 --anchor-rows 24 47 --skip-exhaustive
```
