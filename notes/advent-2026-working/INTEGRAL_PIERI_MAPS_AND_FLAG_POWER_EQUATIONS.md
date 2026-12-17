# Integral Pieri maps, weak Weyl filtrations and equations for flag powers

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 21 — 10 December 2026.** This chapter supplies the next algebraic part of the canonical-filtration construction. It constructs integral comparison maps, proves their exact norm bounds, acquires their rational matrices in compact coordinates, and proves the quadratic equations that recognize powers of exterior products. [Chapter 22](QUANTITATIVE_FLAG_TENSOR_NORMS.md) uses these maps to bound tensor-square errors.

The two preceding chapters prove determinant geometry and the sampling interface, and then construct actual flag lattices and integral-certificate verification. Here “actual” continues to mean the written arithmetic module with its induced metric. A rational representation decomposition will not be substituted for an integral lattice decomposition. The quantum sampling subroutine is not called in this chapter: the constructions proved here are deterministic exact arithmetic that later sampling and rounding algorithms will use.

## 1. Conventions and the representation foundations

Let \(E\) be the totally real coefficient field, \(O\) its ring of integers, and \(U=\bigoplus _{a} a_{a} e_{a}\) an actual \(O\)-lattice of native rank \(\delta\), with positive definite \(E\)-valued form \(h\). Fractional ideals, field elements and maps use the encodings of the preceding chapter. All universal representation maps below are first defined over \(\mathbb Q\) in the displayed basis \(e_{1},\ldots ,e_{\delta}\), and then extended to \(E\). At a real place they carry the exterior and tensor metrics induced by \(h\).

A shape \(\mu =(\mu _{1}\ge \ldots \ge \mu _{\delta}\ge 0)\) has \(l=\mu _{1}\) columns. Their heights are listed from right to left, increasingly. Write \(\omega _{g}=(1,\ldots ,1,0,\ldots ,0)\), with \(g\) ones, and \(\epsilon _{S}=\sum _{a \in  S} \epsilon _{a}\). The space \(T_{\mu}\) is the tensor product of the exterior powers corresponding to the columns. Its highest flag tensor is \(p_{\mu}=\otimes _{i} e_{[c_{i}]}\), of norm one in the standard metric. Let \(V_{\mu}\) be the span of its \(\operatorname{GL}_{\delta}\) orbit, and let \(\operatorname{pr}_{\mu}\) be the orthogonal projection of \(T_{\mu}\) onto \(V_{\mu}\). The actual lattice is \(L_{\mu}(U)=T_{\mu}(U) \cap  V_{\mu}(E)\).

For weights of the same total size, \(\sigma \le \mu\) means \(\sum _{a\le j} \sigma _{a}\le \sum _{a\le j} \mu _{a}\) for every \(j\). Every weight of \(T_{\mu}\) is at most \(\mu\), and its weight-\(\mu\) space is the single line \(\mathbb Q p_{\mu}\): in each exterior factor the first \(c_{i}\) indices maximize every initial partial sum. In particular \(V_{\mu}\) is the unique constituent of \(T_{\mu}\) with highest weight \(\mu\).

We use the following precise classical representation foundations. The irreducible flag representation, its semistandard character and its Weyl dimension formula were stated in the preceding chapter. We also use complete reducibility of polynomial \(\operatorname{GL}\) representations in characteristic zero, the existence of a highest-weight vector in every nonzero constituent, and Schur's lemma. Complete reducibility can here be obtained by taking invariant orthogonal complements for the unitary group and using its Zariski density. Finally, we use the Littlewood–Richardson multiplicity rule in the following form: the multiplicity of \(V_{\lambda}\) in \(V_{\nu}\otimes V_{\nu'}\) is the number of semistandard tableaux \(P\) of shape \(\nu '\) and weight \(\lambda -\nu\) for which every right-to-left column prefix \(\nu +\sum _{j\le i} \epsilon _{P_{j}}\) is a shape. The one-column case is Pieri's rule: \(V_{\mu +\epsilon _{S}}\) occurs once in \(V_{\mu}\otimes \wedge ^{c}\) when \(|S|=c\) and \(\mu +\epsilon _{S}\) is a shape. These are representation-theoretic foundations, not algorithms returning integral bases or small forms. All integral comparisons, normalizations, operator bounds and matrix algorithms used below are proved here.

For reference, put

\begin{align*}
 & d_{ab}(\mu )=\mu _{a}-\mu _{b}+b-a, \\
 & n_{\mu}=\dim  V_{\mu}=\prod _{a<b} d_{ab}(\mu )/(b-a), \\
 & D(\mu )=\prod _{a<b} d_{ab}(\mu )=n_{\mu} \prod _{j=1}^{\delta -1} j!. \tag{1}
\end{align*}

There is no assumption that the rational projection \(\operatorname{pr}_{\mu}\) preserves \(L_{\mu}\) or the ambient lattice. Its adjoint is nevertheless equivariant. Indeed tensor representations satisfy \(\rho (g)^{*}=\rho (g^{t})\); taking adjoints in an intertwining identity and replacing \(g\) by \(g^{t}\) proves that the adjoint intertwines too. Thus \(AA'^{*}\) is a scalar whenever \(A,A'\) have the same irreducible target and the same source. Orthogonality and operator norms of universal equivariant maps are independent of the real place and of \(h\). An invertible change from an orthonormal basis to the written basis carries the standard induced metrics to those of \(h\) and commutes with every equivariant map. This observation is a proof of metric transport, not a replacement of the written Gram matrix by a different one.

## 2. What a weak Weyl filtration asserts integrally

Exterior multiplication, exterior comultiplication and permutations of tensor factors are defined over \(\mathbb Z\). Comultiplication sends \(e_{S}\) to the signed sum over disjoint partitions of \(S\) of the specified sizes. Tensor products and compositions of these operations, with an overall sign, will be called elementary natural maps. They carry the corresponding actual \(O\)-modules into one another, including their fractional coefficient ideals.

Let \(X=V_{\nu}\otimes V_{\nu'}\) inside \(T=T_{\nu}\otimes T_{\nu'}\). Suppose a finite ordered set \(A\) indexes shapes \(\lambda _{\alpha}\), nonzero equivariant maps \(R_{\alpha}:X\to V_{\lambda _{\alpha}}\), and elementary natural maps \(\pi _{\alpha}:T\to T_{\lambda _{\alpha}}\). A weak Weyl filtration means that \(x\mapsto (R_{\alpha} x)_{\alpha}\) is a rational isomorphism and that

\begin{align*}
 & \pi _{\alpha}=R_{\alpha} \text{ on } X_{\le \alpha}, \\
 & X_{\le \alpha}=\bigcap_{\beta >\alpha} \ker  R_{\beta}. \tag{2}
\end{align*}

Let \(B=T(U) \cap  X(E), B_{\le \alpha}=B \cap  X_{\le \alpha}(E)\), and \(B_{<\alpha}=B_{\le \alpha} \cap  \ker  R_{\alpha}\). These are actual saturated submodules, and (2) gives an injection

\begin{align*}
 & B_{\le \alpha}/B_{<\alpha} \to  L_{\lambda _{\alpha}}(U). \tag{3}
\end{align*}

Its image has full rank and finite index. It need not be the entire target lattice. All index information remains in the acquired image of the actual map. The tensor product of the two actual Weyl lattices equals \(B\): each Weyl lattice is a saturated direct summand of its ambient \(O\)-module, so adapted splittings in the two factors prove the assertion by distributing their tensor product.

Here is a useful criterion, with its integral conclusion included. Assume that \(R_{\alpha} R_{\beta}^{*}=0\) for \(\alpha \ne \beta\) and that the common kernel of the \(R_{\alpha}\) is zero. Assume also that \(\lambda _{\beta}<\lambda _{\alpha}\) in strict dominance implies \(\alpha <\beta\). Finally assume that \(\operatorname{pr}_{\lambda _{\alpha}} \pi _{\alpha}-R_{\alpha}\) is a linear combination of \(R_{\gamma}\) with \(\gamma >\alpha\) and \(\lambda _{\gamma}=\lambda _{\alpha}\). Then (2) holds.

To prove this, Schur's lemma gives \(R_{\alpha} R_{\alpha}^{*}=\Pi _{\alpha} I\) with \(\Pi _{\alpha}>0\). The spaces \(I_{\alpha}=\operatorname{im} R_{\alpha}^{*}\) are mutually orthogonal, span \(X\) by the common-kernel hypothesis, and \(R_{\alpha}\) maps \(I_{\alpha}\) onto its target, multiplying norms by \(\sqrt{\Pi _{\alpha}}\). It vanishes on all the other \(I_{\beta}\). Consequently \(X_{\le \alpha}=\bigoplus _{\beta \le \alpha} I_{\beta}\) and the decomposition in (2) is an isomorphism.

For integrality fix \(\beta \le \alpha\). The last hypothesis gives \(\operatorname{pr}_{\lambda _{\alpha}} \pi _{\alpha}=R_{\alpha}\) on \(I_{\beta}\). If \(\pi _{\alpha}(I_{\beta})\) is nonzero, it is an irreducible representation with highest weight \(\lambda _{\beta}\) inside \(T_{\lambda _{\alpha}}\), so \(\lambda _{\beta}\le \lambda _{\alpha}\). A strict inequality would force \(\alpha <\beta\), contrary to the choice of \(\beta\). Equality therefore holds. There is only one copy of \(V_{\lambda _{\alpha}}\) in \(T_{\lambda _{\alpha}}\), by the highest-weight-line observation in Section 1. Thus \(\pi _{\alpha}(I_{\beta})\) is already in that copy and \(\pi _{\alpha}=R_{\alpha}\) on \(I_{\beta}\). Summing proves (2) and then (3). The same orthogonal decomposition and the same numbers \(\Pi _{\alpha}\) work at every place.

This is weaker than an integral direct-sum decomposition into Weyl modules, and precisely strong enough for later successive rounding. It has not rounded any form or acquired any certificate.

## 3. An explicit integral Pieri map

Fix a shape \(\mu\) and a \(c\)-element subset \(S\) of \(\{1,\ldots ,\delta \}\) such that \(\mu '=\mu +\epsilon _{S}\) is a shape. For \(1\le i\le \mu _{1}+1\) put \(h_{i}=\#\{a:\mu _{a}\ge i\}, s_{i}=\#\{a \in  S:\mu _{a}=i-1\}\), and \(h_{0}=\delta\). The indices in \(S\) with \(\mu _{a}=i-1\) must be the first \(s_{i}\) indices in the interval \(h_{i}+1,\ldots ,h_{i-1}\), because \(\mu '\) is decreasing. The column heights of \(\mu '\) are therefore \(h_{i}+s_{i}\), with zero exterior factors interpreted as the coefficient field.

Comultiply \(\wedge ^{c}\) into \(\otimes _{i} \wedge ^{s_{i}}\), and wedge its \(i\)-th output into the \(\wedge ^{h_{i}}\) factor of \(T_{\mu}\). Permute factors to the right-to-left column convention. This constructs an elementary natural map \(\pi _{\mu ,S}:T_{\mu}\otimes \wedge ^{c} \to  T_{\mu'}\). Choose its overall sign so that

\begin{align*}
 & \pi _{\mu ,S}(p_{\mu} \otimes  e_{S})=p_{\mu'}, \\
 & W_{\mu ,S}=\operatorname{pr}_{\mu'} \pi _{\mu ,S}|_{V_{\mu} \otimes  \wedge ^{c}}. \tag{4}
\end{align*}

The normalization is possible with coefficient exactly one. In the comultiplication of \(e_{S}\), a nonzero resulting tensor has weight \(\mu '\). The only ambient tensor of that weight is \(p_{\mu'}\), up to sign, and it occurs only for \(S_{i}=\{h_{i}+1,\ldots ,h_{i}+s_{i}\}\). Thus exactly one term contributes. The integral map \(\pi\), rather than an arbitrary rescaled intertwiner, fixes the normalization in (4).

We now prove the exact operator norm:

\begin{align*}
 & W_{\mu ,S} W_{\mu ,S}^{*}=\Pi _{S}(\mu ) I, \\
 & \Pi _{S}(\mu )=\prod _{a<b, a \notin  S, b \in  S} d_{ab}(\mu )/(d_{ab}(\mu )-1). \tag{5}
\end{align*}

Every denominator in (5) is positive. If \(a<b\), \(a\notin S\) and \(b\) in \(S\), the shape condition implies \(\mu _{a}>\mu _{b}\), hence \(d_{ab}(\mu )\ge b-a+1\).

By the multiplicity-one part of Pieri's rule, choose an isometric equivariant embedding \(\Phi :V_{\mu'}\to V_{\mu}\otimes \wedge ^{c}\) and write \(W=x \Phi ^{*}\). If \(w=\Phi (p_{\mu'})\), normalization (4) gives \(1=x\langle p_{\mu}\otimes e_{S},w\rangle\). Set \(\kappa (\mu ,S)=\lvert\langle p_{\mu}\otimes e_{S},w\rangle\rvert^{2}\). We must prove \(\kappa =1/\Pi _{S}\). The proof is induction on \(\max  S\), simultaneously in \(\mu\) and \(\delta\); the empty set gives both quantities one.

First reduce to \(\delta =\max  S=i_{0}\). Let \(V^{-}\) be the span of \(p_{\mu}\) under \(\operatorname{GL}_{i_{0}}\) acting on the first \(i_{0}\) coordinates. Wedging the fixed remaining indices into exterior factors of height greater than \(i_{0}\) identifies it isometrically with the flag representation of shape \((\mu _{1},\ldots ,\mu _{i_{0}})\). A highest-weight vector for this smaller Pieri summand is also highest weight for \(\operatorname{GL}_{\delta}\). Indeed the raising matrix \(E_{ab}\) with \(b>i_{0}\) annihilates \(\wedge ^{c}\) of the first \(i_{0}\) coordinates. For a weight \(\sigma\) of \(V^{-}\) and \(j\ge i_{0}\), the first \(j\) coordinates of \(\sigma\) and \(\mu\) have the same sum. With \(j=\max (a,i_{0})<b\), the weight \(\sigma +\epsilon _{a}-\epsilon _{b}\) would violate dominance by \(\mu\), so \(E_{ab}\) annihilates \(V^{-}\) as well. The smaller and larger normalized highest vectors agree up to sign. Both \(\kappa\) and the product \(\Pi\) have consequently reduced to the smaller dimension.

We may now assume \(\delta\) in \(S\). Let \(S^{c}\) be its complement and write \(\Phi (y)=\sum _{A} \Phi _{A}(y)\otimes e_{A}\). Compose \(\Phi\otimes 1\) with exterior multiplication to obtain

\begin{align*}
 & \Psi :V_{\mu'} \otimes  \wedge ^{\delta -c} \to  V_{\mu} \otimes  \wedge ^{\delta}.
\end{align*}

Its target is irreducible of shape \(\mu +\omega _{\delta}\). Its scalar \(\Psi  \Psi ^{*}\) has trace \(\sum _{A} \operatorname{Tr}(\Phi _{A} \Phi _{A}^{*})=\operatorname{Tr}(\Phi ^{*}\Phi )=n_{\mu'}\). Therefore \(\Psi  \Psi ^{*}=(n_{\mu'}/n_{\mu})I\). The vector \(\Psi ^{*}(p_{\mu} \otimes  e_{[\delta ]})\) is highest weight of shape \(\mu +\omega _{\delta}=\mu '+\epsilon _{S^{c}}\), has norm squared \(n_{\mu'}/n_{\mu}\), and its coefficient at \(p_{\mu'}\otimes e_{S^{c}}\) equals, up to sign, the coefficient defining \(\kappa (\mu ,S)\). Hence

\begin{align*}
 & \kappa (\mu ,S)=\kappa (\mu ',S^{c}) n_{\mu'}/n_{\mu}. \tag{6}
\end{align*}

The complement has maximum less than \(\delta\), so induction applies. If \(a\in S,b\notin S\) then \(d_{ab}(\mu ')=d_{ab}(\mu )+1\); in the opposite membership case it is \(d_{ab}(\mu )-1\). Formula (1) gives

\begin{align*}
 & n_{\mu'}/n_{\mu}=\prod _{a<b,a \in  S,b \notin  S}(d_{ab}+1)/d_{ab} \\
 & \mathbin{\cdot}\prod _{a<b,a \notin  S,b \in  S}(d_{ab}-1)/d_{ab}.
\end{align*}

The first product cancels the induction formula for \(\kappa (\mu ',S^{c})\). Equation (6) leaves the reciprocal of (5), completing the proof. No isometric embedding \(\Phi\) has to be computed: it was used only in the proof of the rational scalar (5).

## 4. Why compositions do not accumulate an uncontrolled norm

A semistandard tableau \(P\) of shape \(\nu '\) has right-to-left columns \(P_{1},\ldots ,P_{l}\) of heights \(c_{1}\le \ldots \le c_{l}\). It is \(\nu\)-dominant if \(\nu ^{i}=\nu +\sum _{j\le i} \epsilon _{P_{j}}\) is a shape for every \(i\). Put \(\Pi (P)=\prod _{i} \Pi _{P_{i}}(\nu ^{i-1})\). Then

\begin{align*}
 & \Pi (P)\le D(\nu ), \\
 & \log  \Pi (P)\le (1+\log  \delta ) \sum _{i} \min (c_{i},\delta -c_{i}). \tag{7}
\end{align*}

Here is the telescoping argument, including the comparison that makes it work. Put \(d_{a}(\mu )=\prod _{b>a} d_{ab}(\mu )\) and \(\Psi _{S}(\mu )=\prod _{a \notin  S} d_{a}(\mu )\). The numbers \(d_{a}\) decrease with a and are at least one. Direct cancellation shows \(\Pi _{S}(\mu )=\Psi _{S}(\mu )/\Psi _{S}(\mu +\epsilon _{S})\). If \(S'\) is a column to the left of \(S\) in a semistandard tableau, its entries are componentwise no larger, and its length is no smaller. Thus the complement of \(S'\) has fewer elements and its \(j\)-th element is at least the \(j\)-th element of the complement of \(S\). It follows that \(\Psi _{S'}(\mu )\le \Psi _{S}(\mu )\).

Insert these inequalities between consecutive terms of the product defining \(\Pi (P)\). Everything telescopes to at most \(\Psi _{P_{1}}(\nu )\), which is at most \(D(\nu )\). For the second bound use \(\log (d/(d-1))\le 1/(d-1)\le 1/(b-a)\) in (5). Summing for a fixed a or for a fixed \(b\) is at most \(1+\log  \delta\). Summing by the smaller of the two membership classes gives the stated \(\min (c_{i},\delta -c_{i})\) bound. Formula (7) is uniform over all real metrics on \(U\) and does not involve the condition number of its written Gram.

## 5. A complete weak Weyl filtration of a tensor product

Let \(A(\nu ,\nu ')\) be the \(\nu\)-dominant semistandard tableaux of shape \(\nu '\), and \(\lambda(P)=\nu+\operatorname{weight}(P)\). Order these labels by decreasing lexicographic \(\lambda\); for equal \(\lambda\), use decreasing right-to-left column lexicographic order on tableaux. Within tableaux of a fixed weight write \(Q<P\) if, at the first differing column, \(\epsilon _{Q_{i}}\) is lexicographically smaller than \(\epsilon _{P_{i}}\). This latter order refines the prefix-dominance order.

For \(P\) compose the elementary maps \(\pi _{\nu ^{i-1},P_{i}}\), leaving the remaining columns untouched, to get \(\pi _{P}:T_{\nu}\otimes T_{\nu'}\to T_{\lambda}\). Put \(\widetilde{R}_{P}=\operatorname{pr}_{\lambda} \pi _{P}\) on \(X=V_{\nu}\otimes V_{\nu'}\). Let \(M_{\lambda}=\operatorname{Hom}_{\operatorname{GL}}(X,V_{\lambda})\). Its positive inner product is defined by \(AA'^{*}=\langle A,A'\rangle I\), equivalently \(\langle A,A'\rangle= \operatorname{Tr}(AA'^{*})/\dim  V_{\lambda}\). Define \(\tau _{A}(x)=\langle A(p_{\nu}\otimes x),p_{\lambda}\rangle\).

The preceding chapter constructed actual semistandard vectors \(b_{Q}\) with leading ambient term \(e_{Q}\) and only higher prefix-dominance terms thereafter. For fixed \(P\) let \(M_{<P}\) consist of the \(A\in M_{\lambda}\) such that \(\tau _{A}(b_{Q})=0\) for all semistandard \(Q\ge P\) of weight \(\lambda -\nu\). Define \(R_{P}\) to be the component of \(\widetilde{R}_{P}\) orthogonal to \(M_{<P}\). This is rational orthogonal projection in a written finite-dimensional \(\operatorname{Hom}\) space, not an assumption that an integral orthogonal projection exists.

We prove the triangular assertions that identify this map and its norm. Let \(W\) be the restriction to \(X\) of the composition of the normalized Pieri maps \(W_{\nu ^{i-1},P_{i}}\), acting first on \(V_{\nu}\otimes T_{\nu'}\). For \(A\) equal either to \(W\) or to \(\widetilde{R}_{P}\),

\begin{align*}
 & \tau _{A}(b_{P})=1, \text{ and } \tau _{A}(b_{Q})=0 \text{ unless } Q\le P. \tag{8}
\end{align*}

To see this first use an ambient column tensor \(e_{Q}\). After \(i\) steps its processed part has weight \(\nu +\sum _{j\le i} \epsilon _{Q_{j}}\), inside \(T_{\nu ^{i}}\). It is zero unless that weight is at most \(\nu ^{i}\). At \(Q=P\) every processed leading flag maps to the next leading flag with coefficient one by (4). The triangular expansion of \(b_{Q}\), and the fact that column lexicographic order refines prefix dominance, then prove (8).

For the \(\nu\)-dominant tableaux of weight \(\lambda -\nu\), the matrix \(\tau _{\widetilde{R}_{P}}(b_{Q})\) is unitriangular. These maps are independent. The stated Littlewood–Richardson multiplicity formula says that their number is \(\dim  M_{\lambda}\), so they form its entire basis. Moreover those with \(P'<P\) span \(M_{<P}\): for the reverse inclusion, in a nonzero sum of \(\widetilde{R}_{P'}\) take the largest label with nonzero coefficient and evaluate at its \(b_{P'}\); equation (8) detects exactly that coefficient. It follows that \(R_{P}\) is the unique map satisfying

\begin{align*}
 & R_{P} \perp M_{<P}, \\
 & \tau _{R_{P}}(b_{P})=1, \text{ and } \tau _{R_{P}}(b_{Q})=0 \text{ for } Q>P. \tag{9}
\end{align*}

Both \(W\) and \(\widetilde{R}_{P}\) have the evaluations in (8), so their difference belongs to \(M_{<P}\). Thus \(R_{P}\) is also the orthogonal component of \(W\). Before restricting its domain, the composition of the Pieri maps has operator scalar \(\Pi (P)\): multiply (5) backwards through the composition. Restricting to \(V_{\nu}\otimes V_{\nu'}\) inserts an orthogonal projection in the domain and cannot increase that scalar. Therefore

\begin{align*}
 & R_{P} R_{P}^{*}=\Pi _{P} I,     0<\Pi _{P}\le \Pi (P)\le D(\nu ). \tag{10}
\end{align*}

Gram–Schmidt in the \(\operatorname{Hom}\) basis makes the \(R_{P}\) nonzero and mutually orthogonal for equal \(\lambda\); distinct irreducible targets are automatically orthogonal. Their common kernel is zero, since a nonzero constituent of that kernel would admit a map to its irreducible target, whereas the constructed maps form every \(\operatorname{Hom}\) space. The required dominance ordering in Section 2 follows from decreasing lexicographic \(\lambda\). Finally \(\widetilde{R}_{P}-R_{P}\) is a combination of the earlier tableaux \(P'<P\) for the same \(\lambda\), which are later in the ordered label set \(A\). The criterion of Section 2 now proves the weak Weyl filtration, including its actual integral quotient maps (3).

There are at most \(\dim  V_{\nu'}\) labels, because they are semistandard tableaux of that shape. Each \(\lambda \le \nu +\nu '\), so \(\lambda _{1}\le \nu _{1}+\nu '_{1}\). Equations (7) and (10) are the promised uniform bounds. They do not assert that \(\dim  V_{\nu}\) alone bounds every \(\Pi _{P}\): the factor \(\prod _{j<\delta} j!\) in \(D(\nu )\) has been retained.

## 6. Rectangular tensor squares: explicit labels and maps

Fix \(0<g<\delta\) and \(m\ge 1\). Put \(V_{m}=V_{m \omega _{g}}\), and \(r_{0}=\min (g,\delta -g)\). The labels are partitions \(\alpha\) with at most \(r_{0}\) parts and \(\alpha _{1}\le m\). If \(c_{1}\ge c_{2}\ge\cdots\) are their column lengths, pad this sequence with zeros to length \(m\). Set

\begin{align*}
 & \nu (\alpha )=\sum _{i=1}^{m} (\omega _{g-c_{i}}+\omega _{g+c_{i}}). \tag{11}
\end{align*}

In coordinates this is \((2m-\alpha _{g},\ldots ,2m-\alpha _{1},\alpha _{1},\ldots ,\alpha _{\delta -g})\), with missing parts zero. These shapes are distinct. Order the labels by increasing \(|\alpha |=\sum _{j} \alpha _{j}\), and within equal size by decreasing lexicographic \(\nu (\alpha )\).

For \(0\le c\le r_{0}\) define an elementary natural map

\begin{align*}
 & \pi _{c}:\wedge ^{g} \otimes  \wedge ^{g} \to  \wedge ^{g-c} \otimes  \wedge ^{g+c}, \\
 & \pi _{c}(\xi  \otimes  \xi ')=(-1)^{c(g-c)} \sum  \xi _{1} \otimes  (\xi _{2} \wedge  \xi '),
\end{align*}

where \(\xi \mapsto \sum  \xi _{1}\otimes \xi _{2}\) is comultiplication into degrees \(g-c\) and \(c\). Apply \(\pi _{c_{i}}\) to the \(i\)-th factors of the two copies of \(T_{m \omega _{g}}\), regroup the output factors, and call the result \(\pi _{\alpha}\). Put \(R_{\alpha}=\operatorname{pr}_{\nu (\alpha )} \pi _{\alpha}\) on \(V_{m}\otimes V_{m}\). This definition is not multiplied by an unknown representation-theoretic scalar.

We will prove that these maps have orthogonal images of their adjoints, zero common kernel, the integral weak-filtration property, and

\begin{align*}
 & R_{\alpha}(y \otimes  x)=(-1)^{\lvert\alpha\rvert} R_{\alpha}(x \otimes  y).
\end{align*}

The empty partition is the Cartan component: its image is \(V_{2m \omega _{g}}\), embedded in \(V_{m}\otimes V_{m}\), and \(R_{\mathrm{empty}}\) is orthogonal projection onto it. These assertions will follow from an explicit polynomial calculation rather than an imported rectangular tensor-square decomposition.

## 7. A chart calculation with its exact coefficient

For a matrix \(u\) with rows \(g+1,\ldots ,\delta\) and columns \(1,\ldots ,g\), put \(\gamma _{u}=I+\sum  u_{ba} E_{ba}\) and \(\xi (u)=\gamma _{u} e_{[g]}\). Then \(\gamma _{u} \gamma _{w}=\gamma _{u+w}\). The \(\xi (u)^{m}\) span \(V_{m}\): their span contains a Zariski-open part of the flag orbit, hence the whole orbit span. Write \(D_{c}(u)\) for the minor in rows \(g+1,\ldots ,g+c\) and columns \(g-c+1,\ldots ,g\), with \(D_{0}=1\), and

\begin{align*}
 & D_{\alpha}(u)=\prod _{i} D_{c_{i}}(u) \\
 & =\prod _{c=1}^{r_{0}} D_{c}(u)^{\alpha _{c}-\alpha _{c+1}}.
\end{align*}

With \(\sigma _{\alpha}=R_{\alpha}^{*} p_{\nu (\alpha )}\), the exact identity is

\begin{align*}
 & \langle \xi(u)^m\otimes \xi(u')^m,\sigma_{\alpha}\rangle=D_{\alpha}(u'-u). \tag{12}
\end{align*}

Work first over the reals; polynomial identities then extend to any characteristic-zero field. The left side factors into the pairings of \(\pi _{c}(\xi (u) \otimes  \xi (u'))\) with \(e_{[g-c]}\otimes e_{[g+c]}\). Equivariance and \(\gamma _{u}^{t} p=p\) remove the common \(\gamma _{u}\) and reduce to \(\pi _{c}(e_{[g]} \otimes  \xi (w)), w=u'-u\). In comultiplying \(e_{[g]}\), only the term \(e_{[g-c]}\otimes e_{g-c+1,\ldots ,g}\) contributes to this coordinate. The wedge with \(\xi (w)\) contributes \((-1)^{c(g-c)} D_{c}(w)\), canceling the sign in \(\pi _{c}\). Each factor is exactly \(D_{c}(w)\); their product proves (12), including all repeated column lengths. In particular \(\sigma _{\alpha}\) is nonzero.

We next prove that every highest-weight vector of \(V_{m}\otimes V_{m}\) is a scalar multiple of one of these \(\sigma _{\alpha}\). Complexify the standard real bilinear pairing for the following polynomial argument. A highest-weight vector \(\sigma\) determines

\begin{align*}
 & Q(u,u')=\langle \xi(u)^m\otimes \xi(u')^m,\sigma\rangle,
\end{align*}

a polynomial of degree at most \(m\) in each individual matrix entry. It is nonzero because the chart tensors span. The transpose of a lower unitriangular matrix fixes \(\sigma\). The matrices \(\gamma _{w}\) therefore give \(Q(u+w,u'+w)=Q(u,u')\), so \(Q=Q_{0}(u'-u)\).

For a block diagonal matrix \(\gamma =\operatorname{diag}(\gamma _{1},\gamma _{2})\), of block sizes \(g\) and \(\delta -g\), one has \(\gamma  \xi (u)=\det (\gamma _{1}) \xi (\gamma _{2} u \gamma _{1}^{-1})\). Lower unitriangular blocks show that \(Q_{0}\) is unchanged by adding a multiple of a row to a later row or a multiple of a column to an earlier column. Diagonal blocks multiply \(Q_{0}\) by a character. The minors \(D_{c}\) are unchanged by those row and column operations.

On the open set where every \(D_{c}(w)\) is nonzero, elimination with successive pivots in positions \((g+i,g+1-i)\) reduces \(w\) to a matrix with nonzero entries \(d_{i}\) in precisely those positions and zeros elsewhere. To justify the restriction on operations, the first pivot is in the first row and last column; later-row additions kill entries below it, and earlier-column additions kill entries to its left. Remove that row and column and repeat. The nonvanishing of \(D_{i}\) ensures every pivot is available; rectangular remaining rows or columns are eliminated by the same allowed operations. On the resulting matrices \(D_{c}=\operatorname{sign}_{c} \prod _{i\le c} d_{i}\). They form one diagonal-torus orbit, so the character property gives \(Q_{0}=x \prod _{i} d_{i}^{a_{i}}\), with integer exponents. Here \(x\) is not presumed to be one.

Consequently, on a dense open set,

\begin{align*}
 & Q_{0}=\operatorname{sign}\cdot x \prod _{c} D_{c}^{a_{c}-a_{c+1}},    a_{r_{0}+1}=0.
\end{align*}

Each \(D_{c}\) is irreducible, and distinct \(D_{c}\) are nonassociate. For completeness, a generic \(c\) by \(c\) determinant is irreducible by induction: view it as a linear polynomial in its last row over the fraction field of the other rows. Its coefficient minors have greatest common divisor one, since by induction they are irreducible and no two are associates; the case \(c=2\) has distinct single-variable coefficients. Gauss's lemma then makes this nonzero primitive linear polynomial irreducible over the polynomial ring. Adding unused variables preserves irreducibility. Thus no exponent above can be negative, since \(Q_{0}\) is a polynomial. We obtain a partition \(\alpha =(a_{1},\ldots ,a_{r_{0}})\). Each \(D_{c}\) has degree one in \(w_{g+1,g}\); the product has degree \(\alpha _{1}\) in this entry because its product of leading coefficients is nonzero. Hence \(\alpha _{1}\le m\). By \((12), Q\) and \(\sigma\) are scalar multiples of \(D_{\alpha}\) and \(\sigma _{\alpha}\). This classification uses the exact normalization (12) separately from the character argument that identifies a line.

## 8. The tensor-square decomposition and actual lattice filtration

The shapes (11) are distinct, so Schur's lemma gives \(R_{\alpha} R_{\beta}^{*}=0\) for \(\alpha \ne \beta\). Formula (12) gives \(R_{\alpha}\ne 0\). The common kernel is a representation. If it were nonzero, it would contain a highest-weight vector, hence some \(\sigma _{\alpha}\) by Section 7. But \(\langle R_{\alpha}\sigma_{\alpha},p_{\nu(\alpha)}\rangle=\Vert \sigma _{\alpha}\Vert ^{2}>0\). The common kernel is therefore zero.

If \(\nu (\beta )<\nu (\alpha )\) in dominance, its first \(g\) coordinates have sum \(2gm-\lvert\beta\rvert\le 2gm-\lvert\alpha\rvert\). Thus \(|\beta |\ge |\alpha |\), and if equality holds the lexicographic ordering also puts \(\alpha\) before \(\beta\). The final condition of the weak-filtration criterion is immediate from \(R_{\alpha}=\operatorname{pr}_{\nu (\alpha )} \pi _{\alpha}\). Section 2 proves the claimed weak Weyl filtration on the actual lattice \(L_{m \omega _{g}}(U)\otimes L_{m \omega _{g}}(U)\).

Write \(\Pi _{\alpha}=R_{\alpha} R_{\alpha}^{*}\), a positive rational scalar. Every bilinear form \(F\) on \(V_{m}\) has the unique decomposition

\begin{align*}
 & F=\sum _{\alpha} [F]_{\alpha} R_{\alpha}, \\
 & [F]_{\alpha}=F R_{\alpha}^{*}/\Pi _{\alpha}. \tag{13}
\end{align*}

Indeed \(R_{\alpha}^{*}R_{\alpha}/\Pi _{\alpha}\) is the orthogonal projection onto \(I_{\alpha}\), and these projections sum to the identity. Swapping the two factors is equivariant. The multiplicity-one decomposition just proved says it multiplies \(R_{\alpha}\) by a scalar. Formula (12) evaluates that scalar as \((-1)^{\lvert\alpha\rvert}\) because \(D_{\alpha}(-w)=(-1)^{\lvert\alpha\rvert} D_{\alpha}(w)\). Hence \(F\) is symmetric exactly when its odd-\(|\alpha |\) components vanish.

For the empty partition, \(\pi _{\mathrm{empty}}\) merely permutes tensor factors. It is orthogonal and fixes every pure flag power \(\xi ^{2m}\); these span \(V_{2m \omega _{g}}\), which consists of symmetric tensors. Its composition with projection onto that space is therefore ordinary projection. This proves the Cartan assertion without changing its normalization.

These statements supply the exact component maps and integral comparison maps. [Chapter 22](QUANTITATIVE_FLAG_TENSOR_NORMS.md) proves the trace-norm and weighted-error estimates needed for rounding along the filtration.

## 9. Quadratic equations for a flag power, with a proof of the converse

Let \(0\ne y\) in \(V_{m}(E)\). Then

\begin{align*}
 & y \otimes  y \in  V_{2m \omega _{g}}(E) \\
 & \iff y=z \xi ^{m} \text{ for } z \in  E^{*}, \\
 & \text{where }\xi\text{ is a nonzero decomposable }g\text{-vector over } E. \tag{14}
\end{align*}

The reverse implication is the definition of the Cartan flag span. For the forward implication write \(y=\sum _{i} \eta _{i}\otimes z_{i}\), where \(\eta _{i}\) in \(\wedge ^{g} U_{E}\) are nonzero and the \(z_{i}\) in \((\wedge ^{g} U_{E})^{\otimes (m-1)}\) are independent. For \(m=1\) there is one \(z_{i}=1\). Apply \(\pi _{1}\) to the first exterior factor of each copy of \(y\). This map vanishes on \(\xi\otimes \xi\) when \(\xi\) is decomposable, hence on every \(\xi ^{2m}\) and on their span \(V_{2m \omega _{g}}\). Independence of the \(z_{i}\otimes z_{j}\) gives \(\pi _{1}(\eta _{i} \otimes  \eta _{j})=0\) for every pair \(i,j\).

Let \(W_{E}\) be the smallest subspace that supports all the \(\eta _{i}\). It is the span of their contractions into degree one: if \(\eta \mapsto \sum  \eta _{1}\otimes \eta _{2}\) is comultiplication into degrees \(g-1\) and 1, take all vectors sum \(f(\eta _{1}) \eta _{2}\) as \(f\) varies. To prove this, let \(W_{0}\) be that span. Every linear functional \(\ell\) annihilating \(W_{0}\) has contraction \(i_{\ell} \eta _{i}=0\), since all its pairings with degree-\((g-1)\) functionals vanish. Expand in a basis adapted to \(W_{0}\): contraction by each dual coordinate outside \(W_{0}\) then says that every coefficient involving that outside coordinate is zero. Thus \(\eta _{i}\) belongs to \(\wedge ^{g} W_{0}\). Conversely every supporting subspace contains all the displayed degree-one contractions, proving minimality. Contracting the first factor of \(\pi _{1}(\eta _{i} \otimes  \eta _{j})=0\) now gives \(x \wedge  \eta _{j}=0\) for every \(x\) in \(W_{E}\).

Choose a basis of \(W_{E}\) and extend it to \(U_{E}\). The equation \(x \wedge  \eta _{j}=0\) for each basis vector \(x\) says that every nonzero coordinate wedge of \(\eta _{j}\) contains that vector. Thus \(\eta _{j}\) is divisible by the exterior product of a basis of \(W_{E}\), so \(\dim  W_{E}\le g\). Since \(\eta _{j}\ne 0\) lies in \(\wedge ^{g} W_{E}\), the opposite inequality also holds. All \(\eta _{j}\) therefore lie in the same one-dimensional line \(\wedge ^{g} W_{E}\). The tensor \(y\) is symmetric in its \(m\) exterior factors, as every element of \(V_{m}\) is. It lies in this line in the first factor, hence in every factor; therefore \(y\) belongs to \((\wedge ^{g} W_{E})^{\otimes  m}\), proving (14).

The arithmetic statement is exact. For \(W=U \cap  W_{E}\), saturation and an adapted pseudo-basis give

\begin{align*}
 & L_{m \omega _{g}}(U) \cap  E y=(\wedge ^{g} W)^{\otimes  m}. \tag{15}
\end{align*}

This follows by distributing an \(O\)-module complement of \(W\) through exterior and tensor powers: the pure \(W\) line is a direct summand, so intersection with its field span returns its actual coefficient ideal. No saturation of a larger convenient lattice is being substituted.

Together with Section 8, (14) says that all the equations \(R_{\alpha}(y \otimes  y)=0\) for nonempty \(\alpha\) recognize the nonzero flag-power cone. Odd components vanish automatically on a square. A quadratic form vanishes on every flag power precisely when its Cartan component is zero: the squares of flag powers span \(V_{2m \omega _{g}}\), so this is both necessary and sufficient. Thus (13) also identifies the entire degree-two ideal of this cone. It makes no assertion that a prescribed system has a nonzero solution.

A promised solution can be read without extracting an \(m\)-th root in \(E\). Choose a nonzero Pluecker coordinate \(\xi _{S_{0}}\). The ambient coordinates of \(y\) at \((S_{0},\ldots ,S_{0})\) and at \((S_{0},\ldots ,S_{0},S)\) have ratio \(\xi _{S}/\xi _{S_{0}}\). They determine \(\xi\) projectively. Then \(W_{E}=\{x:x \wedge  \xi =0\}\), and \(W=U \cap  W_{E}\) is acquired by exact linear algebra and saturation. The compact-coordinate method of the preceding chapter evaluates these ambient coordinates without expanding the full tensor. One can verify the resulting flag power and all quadratic equations exactly. This is a reader and a verifier for an already obtained \(y\), not an algorithm producing \(y\).

## 10. Compact acquisition of the maps, metrics and lattice sections

We now justify an original-bit bound for the constructions above. Let \(\beta\) encode the entire field, ideals, basis and Gram of \(U\). Let \(l\ge 1\) bound the total number of columns of the input shapes; for a rectangular square one may take \(l=2m\). Set \(B=(1+l)^{C_{0} \delta ^{2}}\) for a fixed absolute \(C_{0}\). All relevant dimensions, their fixed powers and \(2^{\delta}\) are bounded by \(B\) after increasing \(C_{0}\). The algorithms below have time and output bit size \((B \beta )^{C}\) for an absolute \(C\). This is polynomial in the original input height, with an exponent independent of \(\delta\) and \(l\). The dependence on the numerical shape size is displayed in \(B\); it has not been replaced by a polynomial in \(\log l\).

The preceding chapter constructs a rational flag-grid basis \(w_{k}=\gamma _{k} p_{\mu}\), its semistandard coordinate matrix \(Y\) and its exact Gram. Every coordinate of \(\gamma  p_{\mu}\) is a product of minors of \(\gamma\). Hence the action of a rational matrix \(\gamma\) on \(V_{\mu}\) is computed by evaluating \((\gamma  \gamma _{k})p_{\mu}\) and changing coordinates by \(Y\). The number of minors, their sizes and their coefficient heights are bounded polynomially in \(B\) and the written input. Exterior metrics are likewise products of determinants, and compact Grams are obtained by conjugating with \(Y^{-1}\). This method never writes all \(\delta^{\sum\text{column heights}}\) ambient tensor entries.

The tableau labels are enumerated column by column. Every \(\nu\)-dominant prefix extends to a full tableau by adjoining the initial columns \([c_{i+1}],\ldots\): these are semistandard and preserve the shape condition. Thus the number of prefixes at each length is at most the number of full semistandard tableaux, bounded by \(\dim  V_{\nu'}\). Each prefix has at most \(2^{\delta}\) next columns to test. This gives a polynomial-in-\(B\) enumeration, including all multiplicities rather than guessing a single constituent.

To acquire the \(\operatorname{Hom}\) space \(M_{\lambda}\), compute the compact representation matrices of \(I+E_{ab}\) for all \(a\ne b\). Solve the rational linear equations \(A\rho _{X}(I+E_{ab})=\rho _{\lambda}(I+E_{ab}) A\). These integer transvections generate a Zariski-dense subgroup of \(\operatorname{SL}_{\delta}\): their integer powers are dense in each algebraic one-parameter root subgroup, and those subgroups generate \(\operatorname{SL}_{\delta}\). Scalars act with the same total degree on source and target. Thus the solution space is exactly the \(\operatorname{GL}\)-equivariant \(\operatorname{Hom}\) space. The \(\operatorname{Hom}\) inner product is the rational formula \(\operatorname{Tr}(AA'^{*})/\dim  V_{\lambda}\) using the acquired Grams.

There is no need to expand the elementary maps \(\pi _{P}\) into exponentially many signed terms. In the actual coordinate basis \(y_{Q}\) of the preceding chapter, \(b_{Q}-y_{Q}\) is a combination of \(y_{Q'}\) with \(Q'>Q\). Consequently vanishing of \(\tau _{A}\) on all \(b_{Q}\) for \(Q\ge P\) is equivalent to vanishing on the corresponding \(y_{Q}\); after the higher vanishings, the normalization at \(P\) also agrees. The uniquely defining equations (9), including orthogonality to the acquired \(M_{<P}\), are therefore a rational linear system in compact matrices. They acquire the precise normalized \(R_{P}\), with every denominator retained. Formula (13), or inversion of the stacked decomposition map, acquires the form-component maps.

For a rectangular square the \(\operatorname{Hom}\) space to \(V_{\nu (\alpha )}\) is one-dimensional by Sections 7–8. Take \(u\) to have ones in the positions \((g+i,g+1-i), i\le r_{0}\), and zeros elsewhere. Its \(D_{\alpha}(u)\) is a known sign. The coefficient at \(p_{\nu (\alpha )}\) of \(A(p_{m \omega _{g}} \otimes  \xi (u)^{m})\) must equal that sign, by (12). This single normalization determines \(R_{\alpha}\) from its \(\operatorname{Hom}\) line. It handles repeated parts and does not leave an undetermined scalar. There are at most \((m+1)^{r_0}\) labels.

The saturated lattice sections and their projections are equally explicit. In the universal \(\mathbb Z\)-lattice \(L_{\nu}(\mathbb Z^{\delta})\otimes L_{\nu'}(\mathbb Z^{\delta})\), use the \(y_{Q}\otimes y_{Q'}\) basis and split by total weight \(\sigma\). The maps above preserve weights. Exact rational kernels and HNF give the nested saturated sublattices in each weight space; an adapted integer basis gives projections onto each section along its complement. For the actual pseudo-basis of \(U\), the entire weight space is multiplied by the single ideal \(a^{\sigma}=\prod _{a} a_{a}^{\sigma _{a}}\). The same weight-preserving integer projections therefore extend to \(O\)-linear projections of the actual \(B\) onto its \(B_{\le \alpha}\). This is why an arbitrary rational orthogonal projection would not suffice. Images in (3), their HNF bases and their actual indices can then be computed from the written map and ideal bases.

Finally, the systems just described have dimensions polynomial in \(B\) and coefficients of polynomial bit length in \(B\) and \(\beta\). Clearing denominators and applying determinant bounds to minors proves polynomial bit bounds for their rational solutions and Gram inverses; exact rational elimination and HNF have polynomial bit complexity. Ideal products use exponents at most \(\delta  l\) and written generators, so their bit lengths have the same bound. These observations charge \(\operatorname{Hom}\) Gram–Schmidt denominators, original metric coefficients and actual lattice changes. No bound on the number of bits of a later sampled or improved form has been assumed here; such a bound must be proved by the later algorithm that produces it.

## 11. A small example and the use of the comparison maps

Take \(\delta =2, g=1\) and \(m=1\). The square \(U_{E}\otimes U_{E}\) has two labels. The empty label is the symmetric square; \(\alpha =(1)\) has \(\nu (\alpha )=(1,1)\), and \(\pi _{1}(x \otimes  y)=x \wedge  y\). The latter has squared operator norm two in the standard metric, since its adjoint sends \(e_{1} \wedge  e_{2}\) to \(e_{1}\otimes e_{2}-e_{2}\otimes e_{1}\). On the intersection with the antisymmetric constituent its image is \(2 \wedge ^{2} U\), whereas on the full tensor lattice its image is \(\wedge ^{2} U\). The rational orthogonal decomposition therefore does not decompose the actual tensor lattice into the two constituent intersections. This illustrates why (3) uses filtered intersections, rather than inferring lattice images from orthogonal constituents. For \(g=1,m=2\), condition (14) instead says that a nonzero symmetric quadratic tensor whose square lies in the fourth symmetric power is a scalar times a square of a vector; the ratio reader recovers the line without taking a square root in the coefficient field.

Chapters 22–24 use the integral comparison maps and their Pieri norms for the tensor-square estimates of primary Sections 21.2–21.6, randomized rounding and the square-root step. Chapters 25–28 prove form improvement and control its sampling and shape errors. Chapters 29–31 combine these bounds with the real-field tower and exactification to construct Find.

## 12. Provenance and exact scope

This is an original exposition of the operative arguments in Sections 20.4–20.5 and 21.1 of the primary *Quasi-polynomial quantum algorithms for lattices*, together with the compact-map portion of Appendix D.1. Section 2 reproves the integral weak-filtration criterion of Section 20.2. The predecessor constructions of actual Weyl lattices, compact flag-grid coordinates and saturation are those already proved in Chapter 20 of this working manuscript. The classical highest-weight and Littlewood–Richardson facts in Section 1 are expressly named foundations; no canonical-filtration or quantum algorithm is imported as a foundation.

The primary is pinned at [the audited source PDF](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The full local readable source used for the proof audit has SHA-256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`. The published predecessor is [Actual flag lattices and integral certificates](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/ACTUAL_FLAG_LATTICES_AND_INTEGRAL_CERTIFICATES.md). [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) gives the completed Find construction.
