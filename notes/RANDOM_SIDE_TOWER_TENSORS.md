# A random child tag before the parent word is known

Let \(P_L,P_R\) be two input-prepared laws on physical child records in the same \(D\) additive coordinates. Change the sign of the second source if the original tower uses a difference. The wanted parent is a nonzero integral word \(f\) passing the original lattice and energy checks. One tensor factor draws a fair bit and prepares the corresponding child. Its record and tag may then be measured. All draws below are independent. Mixed-state sampling suffices; a clean child preparation also gives the corresponding coherent circuit before measurement.

## Whole-digit balanced allocations need one free coordinate

For fixed \(f\), let \(\mathcal A_f\) be the set of its legal monotone balanced splits \(f=u+v\) with at most one coordinate having both \(u_i,v_i\ne0\). Monotonicity means both pieces have the sign of \(f_i\) and magnitude at most \(|f_i|\). The coefficient tower always supplies such splits for the two caps \(\lceil\|f\|^2/2\rceil\). Every left allocation determines its right partner uniquely. Define the overlap in the actual two proposals by
\[
 \alpha_f=\sum_{(u,v)\in\mathcal A_f}\min\{P_L(u),P_R(v)\}.
\]
Use probabilities on distinct physical records, summing multiplicities first if a child has several legal histories. One can restrict \(\mathcal A_f\) further by any actual joint grade or interface tests; the same theorem holds for that restricted overlap.

**Readout.** If \(\alpha_f\ge\alpha>0\), then \(t=\lceil\log(2D)/\log(4/3)\rceil\) random-side records produce a vector agreeing with \(f\) outside at most one unknown coordinate with probability at least \(\alpha^t/2\). At each coordinate take an observed digit of largest absolute value, breaking ties by a fixed rule. Try every single coordinate as free and solve the original affine lattice problem on that slice. Its dimension is at most one when the coordinates are the full physical readings. This recovers a globally shortest word if \(f\) is such a word. There are no draws conditioned on equal prime residues.

**Proof.** The normalized common weight \(\min(P_L(u),P_R(v))/\alpha_f\) is a law on complete splits. Each child marginal multiplied by \(\alpha_f\) is dominated by its corresponding input proposal. Thus the measured random-side law has a mixture component of weight \(\alpha_f\) that draws a common-law split and emits one fair side. This component is used only in the proof. On \(t\) draws it contributes \(\alpha_f^t\) times the product of these laws. Let \(p_i\) be the probability of a shared nonzero at coordinate \(i\) in such a split. Since \(\sum_i p_i\le1\), at most one \(i\) has \(p_i>1/2\). At any other site with \(f_i\ne0\), a fair side emits the full digit with probability at least \((1-p_i)/2\ge1/4\). By monotonicity no other digit can override a full one in the maximum-absolute-value rule. A zero digit is always recovered. The union bound over the sites proves the claim. With \(h\) shared coordinates per split the same proof needs at most \(2h\) free sites. The sharper bound of one holds at \(h=1\).

Trying all free sites costs polynomial work per batch. Repeating costs \(O(\alpha^{-t}\log(1/\delta))\) batches for failure probability \(\delta\) at a qualifying word. A coherent preparation that also guesses the free site uniformly gives unconditioned verified probability at least \(\alpha^t/(2D)\) in ideal arithmetic. Both the overlap and the probability refer to the proposals *before* choosing any observed split or learning \(f\). For uniform proposals on a common half-ball of size \(N\), the earlier balanced-split count gives \(\alpha_f\ge 2^{|\operatorname{supp} f|}/((1+|\operatorname{supp} f|)N)\). This explicit bound can be exponentially small. Disjoint fitted child windows or tilts enter via their own actual \(P_L,P_R\). [Balanced-split coverage](BALANCED_SPLIT_SHELL_COUNT.md)

There is also an upper bound for those uniform proposals. With \(s=|\operatorname{supp} f|\), at most \(2^s\) whole-site assignments and \(2^{s-1}(\|f\|_1-s)\) assignments with one shared site exist even before the two cap tests. For \(2\le B=\|f\|^2\le D/4\), put \(h=\lfloor B/2\rfloor\). The half-ball contains at least \(2^h{D\choose h}\ge(2D/h)^h\ge 2^{4h}\) words. Since \(s,\|f\|_1\le B\), it follows that \(\alpha_f\le 4(1+B)2^{-B}\). Thus for linear \(B\) in this range the balanced multiplicity alone cannot supply the required overlap on the uniform half-balls. Both bounds concern this specified family of splits.

## An unknown low-rank common cloud

The following construction permits dense matching records and an unknown common affine space. Suppose the two proposals dominate, with weight at least \(\beta>0\) each, the respective laws of
\[
                     C+E_L,\qquad f-C+E_R .                       \tag{1}
\]
Here \(C\) has some common law in an unknown affine space of dimension at most \(r\). The two physical child samplers never need to prepare \(C\) jointly. No point or direction of its space is supplied. In particular \(C\) can have arbitrarily many values and \(f\) can have zero individual sampling probability on both sides.

Take \(m=r+2\) independent random-side draws. If both sides occur, form the explicit sum \(W\) of the affine hull of the left records and the affine hull of the right records. This is a known affine flat of dimension at most \(m-2=r\). When \(E_L=E_R=0\), it contains \(f\) with probability at least \(\beta^m/2\). This result uses neither a lower bound on the dispersion of \(C\) nor any bound on the number of records at an individual residue.

To see it, thin the two dominating components to the common weight \(\beta\). On the event of \(m\) component draws choose the latent \(c_1,\ldots,c_m\) before the independent side bits. Choose any nonzero affine dependence \(w\), so \(\sum_j w_j=\sum_j w_j c_j=0\). Pick a nonzero pivot coefficient. Whatever bits were drawn off that pivot, at least one value of its bit makes \(A=\sum_{j\in L} w_j\ne0\), because changing the bit changes \(A\) by a nonzero scalar. Designate exactly one such value, using only the latent positions and the other bits. Its probability is \(1/2\), even conditional on the latent positions. On that event both sides occur, and
\[
 \sum_{j\in L}\frac{w_j}{A}c_j
       +\sum_{j\in R}\frac{-w_j}{A}(f-c_j)=f .
\]
Each set of coefficients sums to one. Thus the written flat contains \(f\), although the algorithm computes none of the dependence coefficients. The argument uses only field arithmetic. It applies over rational or lower-field coordinates and over a finite residue field. A finite-field flat must still be lifted physically.

### Faulty positions and exact affine slices

Outside an unknown fixed set of \(k\) positions assume \(\Pr[E_{L,i}\ne0]\le\rho_L\) and \(\Pr[E_{R,i}\ne0]\le\rho_R\), with
\[
                          a=m(\rho_L+\rho_R)<1/2 .
\]
Couple both potential errors conditional on each sampled \(c_j\) before drawing the side bits. Designating the pivot bit has conditional probability exactly \(1/2\), even given all potential errors and all nonpivot bits. It leaves their unconditional law unchanged. The same affine combination of *observed* records therefore gives a point \(g\in W\) with \(\Pr[g_i\ne f_i]\le a\) at every good site, conditional on the designated event. It suffices to union bound the potential errors from both sides at all \(m\) draws. No bound on the numerical size of the affine coefficients is needed.

Use \(t\) independent batches with \(D\exp[-2t(1/2-a)^2]\le1/2\). With probability at least \((\beta^m/2)^t/2\) there are points \(g_\ell\in W_\ell\) agreeing with \(f_i\) on a strict majority of batches at every good coordinate. This statement concerns one and the same \(f\). To construct slices, write a free affine parameter of dimension at most \(r\) for each \(W_\ell\). In the product parameter space include all \(O(Dt^2)\) affine equations of coordinate equality between batches. Enumerate their consistent intersection flats by at most \(rt\) independent equations. On each flat identify equal coordinate functions. Select a strict majority class per coordinate where it exists, freely allowing up to \(k\) exceptional coordinates. When the true parameters are on several hyperplanes, the intersection of all those hyperplanes is in the bank and has exactly their forced equalities.

The output is an explicitly parameterized affine flat. Its rank is at most \(2r+k\). Indeed take \(s\) independent output coordinate linear parts among good positions, restricted to the tangent space of the current parameter flat. Each agrees identically with a coordinate functional of more than \(t/2\) different batch parameter blocks. For any given block, at most \(r\) of the independent functionals can be pulled back from it. Double counting gives \(s\le 2r\). All operations are Gaussian elimination over the coordinate field. With rational physical coordinates, intersect each resulting flat with the original lattice, solve in dimension at most \(2r+k\), and verify. A full trial costs \((1+Dt^2)^{O(rt+1)}D^{O(k)}\) linear algebra and bounded-dimensional lattice calls, times the repetitions for the displayed probability. This is quasipolynomial when \(r,k,1/(1/2-a),\log(1/\beta)\) are polylogarithmic. Over a growing lower field the rank estimate is a field rank, and its actual descendant price is charged. [Exact lattice-slice optimization](PHYSICAL_POSITIONS_AT_OMITTED_WINDOWS.md)

### Fault probability below one quarter, independent of latent rank

For integral latent positions and bounded target digits one can use a different tensor decoding rule. It needs \(\bar\rho=(\rho_L+\rho_R)/2<1/4\) at all but \(k\) sites. Assume \(|f_i|\le H\). Pick a prime \(\ell>2H+1\) of bit length \(O(\log(H+2))\) by random sampling and primality tests; its numerical value is charged in the bounds below. Work modulo \(\ell\), and take \(t\) independent random-side draws. Set \(b_j=0\) on the left and \(b_j=1\) on the right. Negate the observed right records, writing \(v_{ji}\) for the resulting digits. On the common-law component,
\[
               v_{ji}=c_{ji}-b_j f_i+\text{error}_{ji}.
\]
The \(D\) rows \((c_{ji})_{j=1}^t\), together with the constant row, span a single unknown subspace \(U\subseteq\mathbb F_\ell^t\) of dimension at most \(s=r+1\). This follows by reducing the integral augmented sample matrix modulo \(\ell\); rank cannot increase. The tag vector \(b\) is uniform in \(\{0,1\}^t\) independently of that subspace. The *observed* digits need not have this rank.

Choose \(\bar\rho<\tau<1/4\), set \(e=\lfloor\tau t\rfloor\). For any fixed \(U\) of dimension at most \(s\), the probability that the binary tag lies at Hamming distance at most \(2e\) from \(U\) is at most
\[
  2^{-t}
  \left(\sum_{j=0}^s {t\choose j}2^j\right)
  \left(\sum_{j=0}^{2e}{t\choose j}\right).                      \tag{2}
\]
Indeed a fitting codeword agrees with the tag on all but \(2e\) sites. At most \(s\) of the agreeing equations \(u_j=b_j\) on \(u\in U\) imply all the others. Taking a canonical solution of each such system and replacing its nonbinary symbols by zero gives one binary center agreeing on the original sites. Count these centers and their binary balls. The second factor is at most \(2^{t H_2(2\tau)}\), where \(H_2\) denotes binary entropy. Choose \(t\) large enough that (2) and \(D\exp[-2t(\tau-\bar\rho)^2]\) are each at most \(1/4\). This is possible with \(t\) polynomial in \(r,\log(D+2),1/(1/4-\bar\rho)\) by choosing \(\tau\) midway. Conditional on the component draws, each good coordinate has at most \(e\) faults with the asserted joint confidence by independence across draws. The two good events need not be independent.

Enumerate all subspaces spanned by \(s\) written length-\(t\) rows, allowing dependent rows. Discard a proposed \(U\) if the tag is within \(2e\) of it. For each site test which integers \(h\in[-H,H]\) make \(v_i+b h\) agree with a word of \(U\) off at most \(e\) entries. Enumerating the ignored sites and doing linear algebra suffices. At most one integer can pass: two would imply a nonzero multiple of \(b\) agrees with a word of \(U\) off at most \(2e\) positions, and reduction modulo \(\ell\) distinguishes the two trial integers. On the true \(U\), all good sites return \(f_i\). Allow \(k\) guessed free sites and solve the resulting original affine lattice slices. One trial costs \(\ell^{st}(2H+1)2^t D^{O(k+1)}\) times polynomial linear algebra and the dimension-\(k\) original lattice search. A good batch occurs with probability at least \(\beta^t/2\).

Thus polylogarithmic \(r,k,\log(2+H),\log(1/\beta),1/(1/4-\bar\rho)\) give a total quasipolynomial readout. No bound on the size of the integral latent centers or the error values enters this finite-field enumeration. No hyperplane-dispersion assumption is made. The tag is an independent input coin, so its separation from a low-dimensional code is proved on every such cloud.

## Scope at the unresolved join

The overlap and common-law hypotheses concern the two *independently priced* child sources. For exact observations, any common submeasure on matching pairs in a rank-\(r\) affine part supplies (1) after normalization. A flat or a heavy parent word supplied by an external oracle is unnecessary. A full-window quasipolynomial algorithm would need an input argument ensuring enough overlap or low-rank common mass at some minimum, or a preserving and comparably priced cut when both are small. The existence of a balanced split at every word gives a count, while the required overlap uses the actual normalized child laws.
