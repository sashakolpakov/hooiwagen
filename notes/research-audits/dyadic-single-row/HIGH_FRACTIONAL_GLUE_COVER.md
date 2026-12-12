# Exponential fractional covers at the last empty glue grade

Alexander Kolpakov

Every unary dyadic marked source embeds, with its exact first shell, into a two-track graph whose standard half-field cut needs exponentially many affine predicates to separate incompatible affordable labels. The same lower bound holds for fractional predicate weights. One construction has an explicit binary reduced basis. A second has systematic slope \(1\bmod 2\) on the original coefficient tracks.

Write \(E=\mathbb Q(Y)\), \(Y^m=-1\), with \(m\) dyadic, and \(O=\mathbb Z[Y]\). Let \(I\) be the source rank-one \(O\)-module with its written positive definite invariant squared norm \(q\) and unknown minimum \(\mu_0\). It may be nonfree. Scale by a common denominator so \(q\) has integral grades and \(\mu_0\ge1\). All constructions and comparisons below use this scale. Returning a source minimizer requires no knowledge of \(\mu_0\).

## The disjoint separator families

For dyadic \(b\ge8\), let \(M\) be a dyadic multiple of \(b^2\), \(S=b+1\), and \(A=I/MI\). The glue group will be \(A^2\). In left coordinates consider the unequal labels
\[
                         (x,0),\quad(S^{-1}x,0).
\]
Their difference is \(bS^{-1}x\) on the first line. They agree modulo \(bI\) and differ modulo \(MI\) whenever \(x\notin bI\). We choose at most one \(x\) in each nonzero class of \(I/bI\).

An affine \(O\)-coset predicate in the entire glue group restricts to the line \(A\times0\) as an empty set or a single affine submodule coset. The local principality of \(I\) at \(\pi=1-Y\) gives \(A\simeq O/MO\). All its submodules form one chain. A coset separating the two named labels is consequently a **proper subcoset of their one \(bI/MI\) prefix**. Cosets larger than or equal to this prefix include both labels or neither. A single predicate therefore separates at most one of the constructed pairs, even if its subgroup and translation depend on the entire input.

At a cap \(B\), an unequal pair qualifies when the two physical arm costs sum to at most \(B\). If \(N\) of the above pairs qualify, every fractional assignment of nonnegative weights to affine predicates that covers each such pair to total weight at least one has total weight at least \(N\). Sum the \(N\) disjoint covering inequalities. This applies to an arbitrary bank, including singleton predicates, with no restriction on charts or on how the bank is learned. [Conflict certificates and physical costs](CONFLICT_DRIVEN_GLUE_PARTITIONS.md)

## A binary plane preserving the whole first shell

First take \(M=b^2\). On \(A^2\) define \(\eta e_1=S e_2,\ \eta e_2=Y^{-1}S^{-1}e_1\). Take \(u,v\in I^2\) with \(v=\eta u\) in the quotient. Use the sum of the four source costs. Since \(\eta^2=Y^{-1}\), the isometry \((u,v)\mapsto(Yv,u)\) makes this a rank-two source over the degree-\(2m\) dyadic field.

Regrouping the physical coordinates into \((u_1,v_2)\) and \((Yv_1,u_2)\) gives two orthogonal copies of \(\{(z,w):w\equiv Sz\bmod MI\}\). Its scalar binary basis is
\[
                      a=(b-1,-1),\qquad c=(1,b+1).
\]
The determinant is \(M\) and both columns satisfy the congruence. Writing \(w=Sz+Mk\) also gives the same presentation over \(I\), with no free ideal generator. Put \(A_0=b^2-2b+2,\ C_0=b^2+2b+2\). The cost of \(aU+cV\), for \(U,V\in I\), is \(A_0q(U)+C_0q(V)-4\langle U,V\rangle\). When both are nonzero this is at least \((A_0+C_0-4)\mu_0=2b^2\mu_0\). Thus the parent minimum is **\(A_0\mu_0\)**, and its entire first shell consists of one occupied plane containing \(aU\), with \(U\) any source minimizer. The second coordinate of that plane recovers \(-U\).

In the original arm cut, use the physical left word \(xe_1\) and right word \(xe_2\). Their common-coordinate readings are the two unequal labels above, and their total arm cost is \(2q(x)\). The separate planar cut explains how to solve this instance using one unary call, irrespective of the number of predicates needed in the indicated cut.

## The actual parity cut of a systematic \(1\bmod2\) graph

Put \(M=4b^2\) (also \(M=b^3\) works), \(Q=2M\), and \(\widetilde I=I\oplus XI\), with \(X^2=Y\) acting as \(X(z_e,z_o)=(Yz_o,z_e)\). Equip this extension with \(\widetilde q=q\oplus q\). The native two-track graph consists of
\[
     z,e\in\widetilde I,\qquad e\equiv(1+2SX)z\bmod Q\widetilde I,
          \qquad \widetilde q(z)+\widetilde q(e).
\]
For \(I=O\) with coefficient norm this is the ordinary two-track coefficient graph with power-of-two modulus. In general its transported metric is exactly the given source metric on each block.

Let \(K=2+4S^2\). A source winner in either one parity block, with \(e=(1+2SX)z\), attains \(K\mu_0\). Conversely write \(t=(e-z)/2\). Through this cap the norm of \(t-SXz\) is at most \((S+1)\sqrt{K\mu_0}\). This difference belongs to \(M\widetilde I\), whose nonzero words have length at least \(M\sqrt{\mu_0}\), and \(M\ge4b^2>(S+1)\sqrt K\) for \(b\ge8\). Therefore every word through the cap has \(t=SXz\), with exact energy
\[
                     K\widetilde q(z)+4S\langle z,Xz\rangle.
\]
If both parity blocks of \(z\) are nonzero, this is at least \(2(K-4S)\mu_0>K\mu_0\). In a pure block the cross term is zero. The parent minimum is **\(K\mu_0\)**, and all winners recover an original winner by reading the unique nonzero block of \(z\).

The standard parity arms have coordinates \((z_e,t_e),(z_o,t_o)\), each with cost \(q(z_i)+q(z_i+2t_i)\). The matching conditions are \(t_e\equiv SYz_o,\ t_o\equiv Sz_e\bmod MI\). On the first arm take \((x,0)\) and on the second take \((0,x)\). They give the same two *unequal* labels used above and have separate costs \(2q(x)\) and \(4q(x)\). This verifies the obstruction on the actual parity cut of the written multiplier.

## Degree, precision and acquisition costs

For any supplied ordinary basis \(w_1,\ldots,w_m\) of \(I\), put \(U=m\sum_i q(w_i)\). Every binary basis sum has cost at most \(U\). Choose a power of two \(b\ge8(U+1)\). Its binary length is polynomial in the original input. Now all \(2^m-1\) nonzero binary sums are distinct modulo \(2I\) and hence modulo \(bI\). Their qualifying costs \(2q(x)\) or \(6q(x)\) are strictly below the corresponding true parent minimum. Integral grades put all these conflicts through its **last empty grade**. The fractional cover is at least \(2^m-1\) on both exact embeddings. The construction uses only ordinary basis arithmetic, the given scalar mark and binary coefficients. Received first words are decoded by the preceding formulas.

Already for \(I=O\) take arbitrary dyadic \(b\ge8m\) and all nonzero coefficient vectors with entries \(0,\ldots,\lfloor b/(2\sqrt m)\rfloor\). They are distinct modulo \(bO\). Their totals are at most \(b^2/2\) and \(3b^2/2\), respectively, satisfying the same strict caps. Thus the fractional cover is at least \((1+\lfloor b/(2\sqrt m)\rfloor)^m-1\), even exponentially in the binary precision at fixed degree.

There are also inputs with large normalized minimum and polynomial numerical \(b\). On canonical selfdual \(I\) with \(\mu_0\ge m/18\) in sufficiently large degree, transference gives covering radius \(\rho(I)\le m/(2\sqrt{\mu_0})\le9\sqrt{\mu_0}\). Take \(b=8m\). Every class modulo \((b/16)I\) has a representative \(x\) of length at most \((b/16)\rho(I)\). The nonzero classes give at least \((b/16)^m-1\) distinct \(bI\)-prefixes. The two costs satisfy \(2q(x)\le (162/256)b^2\mu_0<A_0\mu_0\) and \(6q(x)\le(486/256)b^2\mu_0<K\mu_0\). For the binary-plane construction the parent scale is \(b^2g(I)\), where \(g(I)=\operatorname{covol}(I)^{2/m}\), by its graph index \((b^2)^{2m}\). Its normalized minimum is \((A_0/b^2)\mu_0/g(I)\). The systematic graph has scale \(2Mg(I)\). With \(M=4b^2\) its normalized minimum is \((K/(8b^2))\mu_0/g(I)\), also of linear order on these sources. [High-minimum source estimates](PROJECTED_DIRECTIONS_HALF_DEGREE.md#how-much-dimension-can-a-small-separated-quotient-remove) · [Covering-radius transference](https://arxiv.org/abs/1907.09020)

## Listing the physical ball in the canonical systematic graph

Take \(I=O\) with its coefficient norm, \(n=2m\), and any dyadic \(b\ge8\). Put \(M=4b^2\), \(Q=2M\), \(H=1+2SX\), and \(K=2+4S^2\) as above. The parent minimum is \(K\). For any rational \(B=\alpha K\ge0\), every physical word through \(B\) can be listed deterministically in \((2n+1)^{O(1+\alpha)}\operatorname{poly}(\beta)\) bit operations, where \(\beta\) includes the written precision and cap.

Write \(e=Hz+Qk\) with \(z,k\in\mathbb Z^n\). The signed shift \(X\) is orthogonal, so Cauchy–Schwarz gives
\[
 Q^2\|k\|^2\le (1+(2S+1)^2)(\|z\|^2+\|e\|^2).
\]
Both \(1+(2S+1)^2\) and \(K\) are less than \(6b^2\) for \(b\ge8\). Since \(Q^2=64b^4\), it suffices to enumerate \(\|k\|^2\le\alpha\). At fixed \(k\) the continuous minimizing input is \(z_* = -(I_n+H^{\mathsf T}H)^{-1}H^{\mathsf T}Qk\). The least singular value of \(H\) is at least \(2S-1\). Completing the square yields
\[
 \|z-z_*\|^2\le B/[1+(2S-1)^2]\le2\alpha.
\]
Round \(z_*\) coordinatewise to \(r\), with either convention at ties. For any integral \(z\), nearest rounding gives \(|r_j-z_{*,j}|\le|z_j-z_{*,j}|\), hence \(\|z-r\|^2\le4\|z-z_*\|^2\). Enumerate the integral differences of squared norm at most \(8\alpha\), reconstruct \(e\), and test the original energy. An integral vector of squared norm at most \(t\) has \(\ell_1\)-norm at most \(\lfloor t\rfloor\), so signed unit-coordinate sums give the claimed count including rejected candidates. The centers and grades use exact polynomial-bit arithmetic. The bound is strict quasipolynomial for \(\alpha=O(\log n)\), including when \(b\) is exponentially large.

Evaluate any written high-bit bank on each listed word's common label and retain the cheapest word per signature. If the bank separates all *unequal* label pairs whose arm costs sum to at most \(B\), this also gives every jointly affordable signature and its exact price from independent arm minimization. Indeed the minimizing arm witnesses in such a signature must have equal labels and occur together on the list. For the mixed search require both arms to be nonzero and handle the pure cases separately. There are no jointly affordable mixed signatures at \(K-1\) for a separating bank, and at most \(4m\) at \(K\), the number of signed choices for the unique occupied coefficient of \(z\). For an arbitrary bank the list still gives exact occupancy by actual source words. The enumeration uses the canonical coefficient cube in both bounds on integer vectors. [High-bit signature prices](EXACT_HIGH_BIT_GLUE_PRICES.md)
