# Recovering hidden switches at scattered checks

Let \(n=4d\ge8\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), and \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). At a prime \(p\equiv1\bmod 2n\), fix \(\omega\) of order \(2n\). In every inverse pair the original Jacobi half-set checks one prime \(P\). Switching that pair removes \(P\) and adds \(\bar P\). After division by the Jacobi generator a mask \(S\) gives \(U_S=\prod_{P\in S}\bar P/P\). The hidden input is a rank-one unimodular Gram and its marked scalar action, promised isometric to some \((U_S,q_0)\). A rational field chart gives \((I,q_\alpha)\) with \(\alpha I\bar I=R\). Raw check lattices have squared lengths larger by \(p\). [Jacobi normalization](JACOBI_HALF_SYNDROME_SVP.md) · [Hidden-input conventions](HALF_RATE_CONJUGATE_SWITCHES.md)

## Random sets of allowed poles

**Theorem.** Fix \(L,C\ge1\), with \(p\le n^L\). Suppose \(U_S\) contains an integral coefficient word \(0\ne f\in U_S\cap R\) with \(q_0(f)\le C\), and \(k=|S|=O(\log^2 n)\). Given an upper bound on \(k\), a bounded-error quantum algorithm recovers all shortest vectors in \(e^{O_C(k)}n^{O_{C,L}(\log n)}\operatorname{poly}(S_{\rm in})\) time when that bound is \(k\). It lists the complete ball through any fixed cap with the constant also depending on the cap. The supports may be scattered arbitrarily. The algorithm finds the word and the chart. The hypothesis on \(f\) is a condition on the integral part of the hidden coefficient chart.

Enumerate the polynomially many possible primes and primitive roots, and the integer coefficient words \(0<q_0(f)\le C\). For such a word form \(Z=\{P \text{ originally checked}:\bar P\mid(f)\}\). For the correct word \(S\subseteq Z\). Its size \(T\) satisfies \(p^T\le|N_K f|\le C^{n/2}\) by AM–GM. Write \(c=\log(7/2)/8\) and set \(m=\min(T,\lfloor n/(25\lceil\log_2p\rceil)\rfloor)\), so \(m\log p<cn/3\). Draw a uniform \(m\)-subset \(A\subseteq Z\) and put \(F_A=\prod_{P\in A}P^{-1}\). Search \(w\in F_AI^{-1}\) with \(w\bar w=\alpha\). Its prescribed-norm cofactor is
\[
       X=\sqrt{N_K\!\left((\alpha)/
                  (F_AI^{-1}\overline{F_AI^{-1}})\right)}
         =1/N_KF_A=p^m .
\]
Thus \(X^{2/n}\le 2^{2/25}<2\). The dyadic prescribed-norm algorithm lists all such \(w\) in quantum quasipolynomial time. If \(S\subseteq A\), a marked isometry of the promised chart supplies one. Check the norm and ideal containment exactly. For every accepted \(w\), \(V=wI\) satisfies \(V\bar V=R\) and \(\bar F_A^{-1}\subseteq V\subseteq F_A\) by duality. Since \(f\) vanishes at all \(\bar P\) for \(P\in A\), \(f\in V\). For every \(x\in V\) of squared length at most \(D\), \(x\bar f\in R\) and \(q_0(x\bar f)\le C^2D\) by negacyclic convolution and \(\|f\|_1\le C\). Enumerate this integer coefficient ball, divide by \(\bar f\), test membership in \(V\), and divide by \(w\). Taking \(D=C\) includes all minimizers. Each accepted chart and anchor certify the complete ball. [Prescribed-norm bound](DYADIC_NORM_COMPLETION.md)

If \(m=T\), all true switches survive. Otherwise \(m\gg k\) for large \(n\) and their survival probability is \((m)_k/(T)_k\ge(m/(2T))^k\), where \((u)_k\) is the falling factorial. From the bound on \(T\), this probability is at least a positive constant depending on \(C\), raised to the power \(k\). Independent repetition, amplification on the correct trial, and exact verification give the stated bound. Fixed small degrees use direct enumeration.

Without an integral anchor, sample from all \(n/2\) original checks. The survival probability is then \((\Omega(1/\log p))^k\). Every accepted \(V\) is \(U_{S'}\) for some \(S'\subseteq A\), by its two ideal bounds and \(V\bar V=R\). For the correct prime and root one must have \(S'=S\) when \((k+m)\log p<cn\). Otherwise \(U_S/U_{S'}\) would be a nontrivial principal unitary ideal of denominator norm at most \(p^{k+m}<e^{cn}\). Thus one can recover the actual mask in \(e^{O(k\log\log(3p))}n^{O_L(\log n)}\operatorname{poly}(S_{\rm in})\) time from the hidden input and the named prime and root. Trying the polynomial menu gives a compatible chart. This is literal quasipolynomial chart acquisition for \(k=O(\log^2n/\log\log(3n))\). One still needs a shortest-vector method for that chart. [Denominator height bound](CLASS_COFACTOR_HEIGHT.md)

For a uniform \(k\)-subset, the probability that an integral anchor of constant energy \(C\) exists is at most \(n^{O(C)}(\log C/\log p)^k\): apply the bound on \(T\) to each integral word. It tends to zero for \(k\gg\log n/\log\log n\).

## What the proper subfield norms preserve

Write \(j\) for conjugation, \(\sigma(\zeta)=-\zeta\), \(\rho=j\sigma\), and \(E=K^{\langle\rho\rangle}\). Partition the \(n/2\) inverse pairs into \(d\) pairs under \(\sigma\). Switch both members at each chosen position \(i\in H\) and neither elsewhere. Write \(U(H)\) for the resulting ideal. Then \(jU(H)=\sigma U(H)=U(H)^{-1}\) and \(\rho U(H)=U(H)\). Multiplying a primitive evaluation point by \(-1\) exchanges the two Jacobi halves.

For every proper subfield other than \(E\), the ideal norm of \(U(H)\) is the unit ideal. Indeed \(\operatorname{Gal}(K/\mathbb Q)\simeq C_2\times C_{2d}\). Any subgroup containing an element of order at least four contains \(\sigma\), the half-power of that element. Among the remaining nontrivial subgroups, only \(\langle j\sigma\rangle\) contains neither \(j\) nor \(\sigma\). Multiplicative norms cancel in the presence of either involution. At \(E\) the unramified paired support gives \(U(H)=V_H R\) and \(N_{K/E}U(H)=V_H^2\). Its class determines \([U(H)]\) after extension and inversion of squaring on the odd class group of \(K\). The field \(E\) is cyclic CM. Its unique involution is conjugation, so every proper subfield of \(E\) is real. This concerns ideal norms, equivalently the group-ring traces on classes. The additive trace of a chosen fractional representative depends on its scalar chart.

For \(|H|=k\) there are \(\binom dk\) distinct classes whenever \(4k\log p<cn\). The quotient for two different sets is a nontrivial unitary ideal of denominator norm at most \(p^{4k}\). All those classes have exactly the same trivial ideal norms away from \(E\). Polynomial-size split \(p\) allow \(k=n^\delta+O(1)\) for every fixed \(0<\delta<1\). [Odd class numbers and unitary generators](SPLIT_FIBER_CLASS_DECODING.md) · [Polynomial-size split primes](SMALL_INDEX_IDEAL_SVP.md)

## Which residue primes can read the remaining class

Set \(r_i=5^i\bmod 2n\) with least positive residues, \(P_i=P(\omega^{r_i})\), \(g_i=[\bar P_i/P_i]\), and \(s_i=1\) if \(r_i<n\) and \(-1\) otherwise. Then \(s_{i+d}=-s_i\), since \(5^d=1+n\bmod 2n\). A paired switch has class \(s_i C_i\), where \(C_i=g_i-g_{i+d}\). Write
\[
        L=\{z\in\mathbb Z^d:\sum_{i<d}z_i C_i=0\},
        \qquad R_d=\mathbb Z[X]/(X^d+1).
\]
The negative wrap on \(C_i\) makes \(L\) an ideal in \(R_d\). Its HNF and target translate are computable from the given charges and target. In the coefficient metric \(L\) is semistable by irreducibility of the isometric action and invariance of its first canonical filtration term. Each \(k\)-paired support can therefore be listed in one fixed-\(\gamma>1\) call when \(\gamma\sqrt{k}<N(L)^{1/d}\). Centering at \(s/2\) handles the full cube when \(\gamma\sqrt d/2<N(L)^{1/d}\). These are specializations of the negative-cycle determinant test. [Marked class relations](DYADIC_WITTPIC_CLASS_STATES.md) · [Component decoding](ALLOCATION_BRANCH_WIDTH.md#a-second-search-using-the-galois-action-on-valuations)

Switching every inverse pair takes the Jacobi ideal to its conjugate, so \(\sum_{i<2d}s_i g_i=0\) and \(f_d(X)=\sum_{i<d}s_iX^i\in L\). Its valuation at \(1-X\) is \(d-1\), since \(f_d\equiv (X-1)^{d-1}\bmod 2R_d\) and \(v_{1-X}(2)=d\). The class group has odd order, and AM–GM gives \(|N(f_d)|^{1/d}\le\sqrt d\). Consequently
\[
                N(L)^{1/d}\le{\sqrt d\over 2^{1-1/d}}.
\]
The cube's opposite vertices give minimum enclosing radius \(\sqrt d/2\). At every fixed \(\gamma>1\), the guaranteed radius of one coefficient-metric call consequently fails to cover the entire cube for large \(d\).

For \(d\ge4\), let \(Q\) be an odd prime ideal dividing \(L\), above \(\ell\). Set
\[
   b=\begin{cases}
          \min(d,2^{v_2(\ell-1)-1}),&\ell\equiv1\bmod4,\\
          \min(d,2^{v_2(\ell+1)}),&\ell\equiv3\bmod4 .
      \end{cases}
\]
**Then \(b^2>2d\).** The order of \(\ell\) modulo \(2d\) is \(t=d/b\) times its order modulo \(2b\). For \(b<d\) this follows by the valuation of \(\ell^{2^j}-1\), with initial residue degree one in the first case and two in the second. Thus \(Q\) is inert over its contraction \(Q_b\) in \(R_b=\mathbb Z[\zeta_{2b}]\). The powers \(1,X,\ldots,X^{t-1}\) are independent over \(R_b/Q_b\) modulo \(Q\), with \(X^t=\zeta_{2b}\).

If \(b\le2t\), write \(5^t=1+4tc'\) with \(c'\) odd. Since \(8bt\mid(4t)^2\), the label \(r_{u+tj}\) is \(r_u+4tc'r_uj\bmod 8bt\). Its sign is positive exactly when \((\lfloor r_u/(4t)\rfloor+c'r_uj\bmod 2b)<b\). For each \(u<t\), those \(2b\) signs therefore describe a translated length-\(b\) half interval with the argument permuted by an odd unit. At \(Y=\zeta_{2b}\), antiperiodicity makes \(\sum_{j<b}s_{u+tj}Y^j\) half the full signed Fourier sum. Changing variables on that sum gives a root of unity times a Galois conjugate of \(1+Y+\cdots+Y^{b-1}=2/(1-Y)\), of norm \(2^{b-1}\). Reduction of \(f_d\in Q\) and the independence just proved would instead place every such coefficient block in \(Q_b\). This excludes every odd \(Q\) under \(b\le2t\). In particular inert descent of one class prime cannot give polylogarithmic-degree independent coefficient syndromes at the full primitive level. Washington proved stabilization for every fixed \(\ell\) in the cyclotomic tower. Horie uses the same binomial linearization in class-group stabilization questions. [Washington, *The non-p-part of the class number in a cyclotomic \(\mathbb Z_p\)-extension*](https://doi.org/10.1007/BF01399512) · [Horie, Lemma 7](https://www.jstage.jst.go.jp/article/tmj/57/3/57_3_375/_pdf/-char/en#page=11)

At \(n=32,\ p=193,\ \omega=94\), the anti-class group has order \(17\), generated by \(g_0\). The automorphism taking \(P_i\) to \(P_{i+1}\) sends \(\zeta\) to \(\zeta^{5^{-1}\bmod64}\). Its square acts by \(2\bmod17\) by the ideal certificate at exponent \(41\). Of the two square roots, only \(11\) satisfies \(f_8(11)=0\bmod17\). The signed paired charges relative to \(g_0\) are \(2,5,4,7,9,14,16,11\). Their 256 binary subset sums give 16 masks in class zero and 15 in every other class. The order of \(11\) in \(\mathbb F_{17}^\times\) is \(16\), so each nonzero class is Galois conjugate to the example with minimum three. Exactly 16 normalized lattices have minimum one with 64 shortest vectors. The other 240 have minimum three with 1,024 shortest vectors. All masks fit the centered list test here since \(17\cdot1000^8>16\cdot1001^8\). [Order certificate](WITTPIC_ALLOCATION.md) · [Galois action and complete shell](SHORT_GALOIS_CLASS_RELATIONS.md) · [Exact relative class number](IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)
