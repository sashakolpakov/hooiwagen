# Recovering trace maps from a polarized ideal interval

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), let \(R=O_K\), and give a fractional ideal \(I\) the squared norm \(q(x)=\operatorname{av}_K(\alpha x\bar x)\) for totally positive \(\alpha\in K^+\). For a specified subfield \(E\), set \(H=\mathrm{Gal}(K/E)\), \(h=|H|\), and \(e=[E:\mathbb Q]\). For every fixed rational \(A\ge1\) and every such \(E\), all integral \(E\)-rank-one endomorphisms of \(I\) of ordinary squared Hilbert–Schmidt norm at most \(Ae\) can be listed in bounded-error quantum \(2^{O_A(\log^2(2n))}\operatorname{poly}(\beta)\) bit time. Here \(\beta\) is the written input length. The metric may have arbitrary totally positive weight.

Write \(T(x)=c\operatorname{Tr}_{K/E}(dx)\). For each \(\sigma\in H\), its scaled coefficient \(b_\sigma=hc\,\sigma d\) lies in \(I/(\sigma I)\) by Vandermonde separation. In squared metric \(q_\sigma(y)=\operatorname{av}_K((\alpha/\sigma\alpha)y\bar y)\), this ideal has determinant scale one because its ideal norm and the geometric mean of the weight are both one. Orthogonality of the Galois coefficients gives \(h^{-1}\sum_\sigma q_\sigma(b_\sigma)=\|T\|_{\rm HS}^2/e\). List each ideal through a fixed squared radius greater than \(2A\). A strict majority of the shifts have their actual coefficients on these lists. [Coefficient identity and integrality](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md#two-integral-measurements) · [Complete unary ball at fixed determinant multiple](QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md)

For each of at most two generators \(g\) of \(H\), try pairs of nonzero entries at \(\kappa,\kappa g\). The majority meets its translate, so one pair gives \(g(d)/d=\kappa^{-1}(b_{\kappa g}/b_\kappa)\). The simultaneous equations for these ratios have solution space zero or \(d_0E\). Try one further nonzero listed coefficient and set \(c_0=b_\kappa/(h\kappa(d_0))\). Correct choices give the original map because replacing \(d\) by an \(E^\times\)-multiple inversely scales \(c\). For trivial \(H\) the coefficient gives the map directly. Verify integrality, rank and squared norm, and deduplicate the matrices. Only a fixed number of lists enter each product, including on false trials. A productive map still requires a physical section test. [Majority reconstruction and original-word tests](SPARSE_GALOIS_ENDOMORPHISMS_AND_RANK_ONE_READOUT.md)

## Acquiring the weight

When the ideal \(B=\alpha I\bar I\) is \(H\)-invariant, integral profiles also recover the polarizing weight of a line. Write a true map as \(T(x)=c_0\mathrm{Tr}_{K/E}(d x)\), with \(c_0,d\ne0\). Its scaled coefficients are \(b_\sigma=h c_0\,\sigma d\), and \(z=b_1=h c_0d\). The coefficient separation and Hilbert–Schmidt calculation give
\[
 \begin{gathered}
 b_\sigma\in I/\sigma I,\qquad z\in R,\qquad
 \operatorname{av}_K|z|\le\sqrt A,\\
 p_\sigma=(\alpha/\sigma\alpha)b_\sigma\bar b_\sigma\in O_K^+,\qquad
 \frac1h\sum_{\sigma\in H}\operatorname{av}_K p_\sigma
                      =\|T\|_{\rm HS}^2/e\le A .
 \end{gathered}                                                     \tag{1}
\]
Here the \(p_\sigma\) are totally positive. Their integrality uses \(B/\sigma B=R\). Their absolute norms all equal \(|N_Kz|^2\). The mean of an algebraic integer in \(R\) is its integral constant coefficient in the power basis. AM–GM at a shift with mean at most \(A\) therefore gives \(|N_Kz|^{2/n}\le\lfloor A\rfloor\). The map and these data transport under rational changes of ideal chart. [Coefficient bounds](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md#two-integral-measurements)

Fix rational \(M>2A\). Use the integral Fourier lists for every possible nonzero \(z\) and for every totally positive \(p\in R\) of mean at most \(M\). The work, including extra samples, is \(2^{O_A(\log^2(2n))}\operatorname{poly}(\beta)\) at fixed \(M\) depending on \(A\). Filter by \(|N_Kz|^2\le\lfloor A\rfloor^n\) and \(N_Kp=|N_Kz|^2\). All retained numbers have polynomial bit height. More than half the shifts have their true \(p_\sigma\) on the list, counting shifts even when their values coincide. [Exact rounded Fourier enumeration](ABOVE_MODULUS_EXTERIOR_FOURIER_SEARCH.md#a-list-controlled-by-the-mean-embedding-size)

Put \(\beta_* = d\bar d/\alpha\). Equation (1) yields
\[
       p_\sigma=z\bar z\,\frac{\sigma\beta_*}{\beta_*},\qquad
       \frac{g\beta_*}{\beta_*}
          =\kappa^{-1}\!\left(\frac{p_{\kappa g}}{p_\kappa}\right).    \tag{2}
\]
Use at most two generators \(g\) of the abelian \(2\)-group \(H\). For each generator try all \(\kappa\in H\) and two profile-list entries. A strict majority intersects its translate, so a correct pair is among the trials for each generator independently. For the resulting ratios \(r_g\) solve \(g v=r_g v\) in \(K^+\) by rational linear algebra. Reject zero solution spaces. A nonzero solution \(v\) has one sign on each \(H\)-orbit of its embeddings, since all \(r_g\) are totally positive. Thus
\[
                    \beta_0=v\,\mathrm{Tr}_{K/E}(v)
\]
is totally positive and satisfies (2). In a correct trial \(\beta_0/\beta_*\in E^\times\). This constructs the weight even when its true field element \(\beta_*\) has large height. Rational nullspaces and the trace produce a representative of polynomial bit height for every trial.

## The ideal interval

Write \(U=(d)I\) and \(Z=(z)\). The assertion \(b_\sigma\in I/\sigma I\), including at every shift whose profile was too large to list, gives
\[
                       Z\,\sigma U/U\ \subseteq R.                    \tag{3}
\]
Define \(U_0\) by putting at each finite prime \(P\) the minimum of \(v_{P'}(U)\) over its \(H\)-orbit. From (3),
\[
         0\le v_P(U)-v_P(U_0)\le v_P(Z),\qquad U=U_0D,\quad D\mid Z .
\]
Every odd prime is unramified. The Galois action is transitive on the primes over each base prime, so the odd valuations of \(U_0\) extend from a fractional \(O_E\)-ideal. At the unique dyadic prime \(\pi R\), with \(\pi=1-\zeta_{2n}\), the relative ramification index is \(h\). Taking \(j\) to be its valuation modulo \(h\) consequently gives
\[
     U_0=(\pi)^j B_E R,\quad 0\le j<h,\qquad
     I\ \subseteq\ C=(\pi^j/d)B_E R\ \subseteq\ I/Z .                \tag{4}
\]
These bounds hold for negative valuations as well. Neither \(U_0\) nor \(B_E\) needs to be computed.

For each \(j\) use the written fractional bounds \(P=I,V=I/Z\) and weight
\[
             \alpha'=\frac{\alpha\beta_0}{(\pi\bar\pi)^j}.
\]
The true scalar line \((\pi^j/d)E\) is polarized by \(\alpha'\). Here \([V:P]=|N_K z|\), so (1) gives \([V:P]^{2/n}\le\lfloor A\rfloor\). The following interval test applies to every subfield at this fixed width.

For any fractional bounds \(P\subseteq V\) and positive weight \(w\), put \(T=[V:P]^{2/n}\). We seek all lines \(sE\) with \(ws\bar s\in E\) and \(P\subseteq sAR\subseteq V\) for some fractional \(O_E\)-ideal \(A\). For each generator \(\sigma\) of \(H\), the two ideals \(P/s,\sigma(P/s)\) lie in \(AR\) with equal index at most \([V:P]\). Their symmetric ideal distance, the product of their indices over the intersection, is at most \([V:P]^2\). Hence the binary projective list on \((P/\sigma P)\oplus R\), with weights \(1,\sigma w/w\), contains the fractional ratio \(y_\sigma=s/\sigma s\) at relative height at most \(2T\). This uses \(y_\sigma\bar y_\sigma=\sigma w/w\). [Fractional chart ratios and their projective height](APPROXIMATE_COFACTOR_IDEALS_AND_RECOVERY_FROM_CORRUPTED_SPLIT_MASKS.md) · [Distance to a polarized extension](DISTANCE_TO_A_POLARIZED_SUBFIELD_EXTENSION.md)

Try the list products for the at most two generators and solve \(u=y_\sigma\sigma u\) simultaneously over \(\mathbb Q\). Each nonzero solution space is one line \(uE\). Check \(wu\bar u\in E\) and \(P\subseteq u((V/u)\cap E)R\). The intersected ideal is the largest possible base ideal and its extension lies in \(V/u\), so these tests are sufficient. For trivial \(H\), test the single line directly. At fixed \(T\) the bounded-error quantum clock is \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\), including all unsuccessful trials. For (4) set \(d_0=\pi^j/u\) and check the original map \(x\mapsto z\operatorname{Tr}_{K/E}(d_0x)/(hd_0)\). [Physical completion of a recovered map](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md#when-a-recovered-map-gives-the-original-shortest-vectors)
