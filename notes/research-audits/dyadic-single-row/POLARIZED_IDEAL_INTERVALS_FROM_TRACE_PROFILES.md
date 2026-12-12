# Recovering trace maps from a polarized ideal interval

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), let \(R=O_K\), and give a fractional ideal \(I\) the squared norm \(q(x)=\operatorname{av}_K(\alpha x\bar x)\) for totally positive \(\alpha\in K^+\). For a specified subfield \(E\), set \(H=\mathrm{Gal}(K/E)\), \(h=|H|\), and \(e=[E:\mathbb Q]\). Assume that \(B=\alpha I\bar I\) is \(H\)-invariant. This is an ideal equality which can be tested on the generators of \(H\). It holds on canonical unitary ideals.

**Map listing.** For every fixed rational \(1\le A<59\), all integral \(E\)-linear maps of \(E\)-rank one on \(I\) whose ordinary squared Hilbert–Schmidt norm is at most \(Ae\) can be listed in bounded-error quantum \(2^{O_A(\log^2(2n))}\operatorname{poly}(\beta)\) bit time when \(E\) is a standard subfield containing \(\mathbb Q(i)\). For any other \(E\) the bound gains a factor \(2^{O_A(e/\log(2e))}\), so it remains strict quasipolynomial if \(e/\log(2e)=O(\log^2(2n))\). Here \(\beta\) is the full written input length. At larger fixed \(A\) the same algorithm lists the maps whose scaled identity coefficient \(z\) passes
\[
             |N_K z|^{2/n}\le c,\qquad c<16\,3^{32/27}
\]
for any fixed positive rational \(c\) below the threshold. For \(n=1\) a map is multiplication by a rational integer and the cost bound gives the finite list directly.

The identity-coefficient algorithm lists \(z\) and the small positive profiles of the other coefficients. Their ratios already determine an archimedean weight up to a base-field scalar. The simultaneous integrality of the coefficients then supplies two ideal bounds for a line polarized by this weight. These data give the hypotheses of the all-lines version of the polarized-interval algorithm. [Identity coefficients and profile lists](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md) · [All polarized lines in an ideal interval](DISTANCE_TO_A_POLARIZED_SUBFIELD_EXTENSION.md) · [Recovering a scalar extension](DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md)

## Acquiring the weight

Write a true map as \(T(x)=c_0\mathrm{Tr}_{K/E}(d x)\), with \(c_0,d\ne0\). Its scaled coefficients are \(b_\sigma=h c_0\,\sigma d\), and \(z=b_1=h c_0d\). The coefficient separation and Hilbert–Schmidt calculation give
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

Fix rational \(M>2A\). Use the integral Fourier lists for every possible nonzero \(z\) and for every totally positive \(p\in R\) of mean at most \(M\). The work, including extra samples, is \(2^{O_A(\log^2(2n))}\operatorname{poly}(\beta)\) at fixed \(M\) depending on \(A\). Filter by \(|N_Kz|^2\le\lfloor A\rfloor^n\) and \(N_Kp=|N_Kz|^2\). Use the stated rational cutoff on \(z\) when requesting only a measured subfamily. All retained numbers have polynomial bit height. More than half the shifts have their true \(p_\sigma\) on the list, counting shifts even when their values coincide. [Exact rounded Fourier enumeration](ABOVE_MODULUS_EXTERIOR_FOURIER_SEARCH.md#a-list-controlled-by-the-mean-embedding-size)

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
The true scalar line \((\pi^j/d)E\) is polarized, since \(\alpha'|\pi^j/d|^2=\beta_0/\beta_*\in E^+\). The index \([V:P]=|N_K z|\). For any fixed \(c<16\,3^{32/27}\), choose rational \(1<S<2\,3^{8/27}\) with \(c<S^4\). Then \(|N_Kz|^{2/n}\le c\) implies \([V:P]\le S^{2n}\). The polarized-interval theorem at distance one thus lists **every** relevant scalar line for a standard \(E\), with control of the height on unsuccessful branches. For the unconditional \(A<59\) statement one may use \(c=58\), since \(58^{27}<2^{108}3^{32}<59^{27}\). For \(H=\{1\}\) directly test multiplication by \(z\). [Polarized-interval theorem and exact threshold](DISTANCE_TO_A_POLARIZED_SUBFIELD_EXTENSION.md)

Given a returned line \(\lambda E\), set \(d_0=\pi^j/\lambda\) and form
\[
                      T_0(x)=\frac{z}{h d_0}\mathrm{Tr}_{K/E}(d_0x).
                                                                         \tag{5}
\]
An \(E^\times\)-rescaling of \(d_0\) leaves this formula unchanged. A correct line therefore gives the full original matrix. Test \(E\)-rank, \(T_0(I)\subseteq I\), and the exact Hilbert–Schmidt bound in the original rational Gram, then deduplicate by matrix. Extra polarized lines and incorrect choices in (2) incur the stated cost and cannot introduce a spurious output.

At larger \(A\), a test on \(Z\) can shrink the interval before a polarized-line call. In this variant retain the initial \(\lfloor A\rfloor\) norm filter and apply the tighter \(c\)-test only to the residual ideal below. On each \(H\)-orbit \(\mathcal O\) of primes meeting its support let \(v_P=v_P(Z)\), including zero at missing support. The definition of \(U_0\) forces \(\min_{P\in\mathcal O}v_P(D)=0\). The number of possible tuples on this orbit is exactly
\[
          m_{\mathcal O}=\prod_{P\in\mathcal O}(v_P+1)
                                      -\prod_{P\in\mathcal O}v_P
\]
for the local interval and minimum conditions. Every singleton orbit, including the dyadic prime, is forced to zero. At a specified bit budget \(b=O(\log^2(2n))\), use an ordinary knapsack on the integer costs \(\lceil\log_2 m_{\mathcal O}\rceil\) to maximize the norm of the selected part \(Z_1\) of \(Z\). The table compares exact integer products bounded by \(A^{n/2}\). Enumerate the at most \(2^b\) choices of \(D_1\mid Z_1\) attaining the orbit minima, using the position of the first zero to generate each tuple once. On a correct branch
\[
                  I/D_1\ \subseteq\ C\ \subseteq\ (I/D_1)/(Z/Z_1).
\]
Use these two endpoints for all subsequent stages when \(N(Z/Z_1)^2\le c^n\). The weight and final map tests continue to use the original data. This test depends only on \(H,z\) and the bit budget. For an identity coefficient supported solely at the dyadic prime it gives an interval of index one at any fixed \(A\).

## Completing a nonstandard base

Set \(H^+=H\cap\langle5\rangle\) and \(F=K^{H^+}\). The subgroup \(\langle5\rangle\) fixes \(i\) and is cyclic, so \(F\) is a standard subfield and \([F:E]\le2\). The case \(F=E\) was handled above. In the quadratic case, apply the all-lines theorem to \(F\) at the same endpoints and weight, keeping the initial \(j\) modulo the **full** \(h\) from (4). The extension of the true \(B_E\) to \(F\) gives a valid intermediate ideal, so the correct line \(\lambda F=(\pi^j/d)F\) is returned. If \(F=K\), take \(\lambda=1\). Put \(w=\alpha'\lambda\bar\lambda\) and test \(w\in F^+\).

Restrict the original ideal bounds divided by \(\lambda\) to possible fractional \(O_F\)-ideals \(C_F\). The necessary and sufficient inequalities at a prime \(q\) of \(F\) are
\[
  \max_{P'\mid q}\left\lceil\frac{v_{P'}(V/\lambda)}{e(P'/q)}\right\rceil
    \le v_q(C_F)\le
  \min_{P'\mid q}\left\lfloor\frac{v_{P'}(P/\lambda)}{e(P'/q)}\right\rfloor .
\]
Reject an empty interval. The corresponding endpoints \(P_F\subseteq V_F\) have \([V_F:P_F]^{[K:F]}\le[V:P]\), by multiplication of the local width bounds with residue degrees. For \(f=[F:\mathbb Q]=2e\) this gives \([V_F:P_F]\le A^{f/2}\). Let \(\rho\) be the nontrivial automorphism of \(F/E\). It suffices to enumerate the distinct ideals \(C_F/\rho C_F\). At a \(\rho\)-fixed prime the order is zero, including at the unique dyadic prime. A moved pair \(q,\rho q\) with interval widths \(a_q,a_{\rho q}\) gives exactly \(1+a_q+a_{\rho q}\) possible differences of the two orders. Enumerate those differences and assign opposite orders at its two places. Every such \(q\) has odd residue characteristic, and its residue field contains the reduction of a primitive \(2f\)-th root, so \(Nq\ge2f+1\). Consequently the number of distinct quotient ideals is at most
\[
          2^{\sum_{\{q,\rho q\}}(a_q+a_{\rho q})}
          \le 2^{\log[V_F:P_F]/\log(2f+1)}
          =2^{O_A(e/\log(2e))}.
\]
The product of the measured numbers of differences gives the exact enumeration cost up to polynomial work per ideal. Factor the finite support before constructing those ideals. [Restriction and bit control](DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md)

If \(C_F=u B_E O_F\) with \(w u\bar u\in E\), then \(a=u/\rho u\) generates \(C_F/\rho C_F\) and satisfies \(a\bar a=\rho w/w\). Check the requisite equality of fractional ideals, then apply Lenstra–Silverberg to this fractional \(O_F\)-ideal and positive value. Their Theorem 1.3 is deterministic polynomial time and gives one generator when it exists. All the generators with this norm are its root-of-unity multiples, at most \(2f\) in this standard dyadic \(F\). For each, test \(a\,\rho a=1\) and solve \(u=a\,\rho u\) over \(\mathbb Q\). Its nonzero solutions give one \(E\)-line. Substitute \(d_0=\pi^j/(\lambda u)\) in (5) and perform the original matrix tests. This works for every residual involution, including complex conjugation, and requires no principality of \(B_E\). [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

There are polynomially many positions per profile entry and a bounded number of list products, with at most \(h\) ramification trials per branch. Each call to the standard all-lines theorem has strict \(\log^2(2n)\) exponent at the fixed slack. Its original-coordinate height bound gives a polynomial-size representative of each \(\lambda\). The restricted ideals, the quadratic Hilbert–90 solution and the final physical matrices have polynomial bit size, also in false trials. Quantum integer factoring, residue field factorization and HNF arithmetic suffice for the local supports. Amplify the bounded-error calls over the full candidate budget. The factor \(2^{O_A(e/\log(2e))}\) only enters at the final nonstandard interval. On a written rational marked Gram the field chart and transported metrics may be computed first by the usual cyclic basis and trace linear algebra.

The construction acquires integral maps meeting a specified cost. Such a map gives an original shortest-vector algorithm when its physical completion is also affordable. For instance, the primal and dual readings obtained from any listed map of fixed ordinary rank give the complete first shell in strict quasipolynomial time. Existence of a qualifying map on an unrestricted high-minimum lattice is a separate hypothesis. [Physical completion and its measured cost](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md#when-a-recovered-map-gives-the-original-shortest-vectors)
