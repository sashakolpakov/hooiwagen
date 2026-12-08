# How many local allocations realize a shortest Hermitian profile?

There are dyadic ideal lattices with \(\Theta(n)\) conjugate prime pairs for which independent uniform choices among the locally allowed allocations recover **any specified shortest profile** with probability at most \(2^{-\Omega(n)}\). This holds for every orientation of the prime pairs and for every shortest profile of the resulting lattice. In a supplied coefficient chart the same construction admits an exact search in the smaller base degree. For polylogarithmic base degree this gives a deterministic quasipolynomial algorithm even at polynomially growing determinant-normalized minimum.

## Retaining an arbitrary base shell

Let \(m\mid n\) be powers of two, \(e=n/m\), \(\zeta=\zeta_{2n}\), \(K_m=\mathbb Q(\zeta^e)\), and \(R_m=\mathbb Z[\zeta^e]\). Use \(K_n,R_n\) upstairs. Start with any nonzero fractional ideal \(U\) of \(R_m\) and any totally positive \(\alpha\in K_m^+\). At degree \(j=m,n\) use squared length \(q_j(x)=\operatorname{Tr}_{K_j/\mathbb Q}(\alpha x\bar x)/j\). Write \(E=\mu(U,q_m)\) and
\[
     G_U=(\det\operatorname{Gram}(U,q_m))^{1/m}
        =N_{K_m/\mathbb Q}(\alpha)^{1/m}(NU)^{2/m}.
\]
Indeed the normalized trace metric with \(\alpha=1\) is the ordinary coefficient metric, and multiplication by \(\alpha\) has determinant \(N(\alpha)\). Fractional ideal norms are positive absolute norms.

Choose a prime \(p\equiv1\bmod 2n\) and \(g\) distinct conjugate pairs \((\mathfrak p_f,\bar{\mathfrak p}_f)\) in \(R_m\) over \(p\). Above \(\mathfrak p_f\) the \(e\) roots are \(r_0\delta^j\), where \(r_0^e\) is its defining base root and \(\delta\) has order \(e\) in \(\mathbb F_p^\times\). Select an interval of \(b\) consecutive positions in this cyclic order, where \(2\le b<e\). Pair each place \(P_i\) in the interval with its complex conjugate \(\bar P_i\) above \(\bar{\mathfrak p}_f\). There are \(t=gb\) pairs. For any binary mask \(\epsilon\), let \(A_\epsilon\) contain, to exponent one, \(P_i\) if \(\epsilon_i=1\) and \(\bar P_i\) otherwise. Set
\[
               L_\epsilon=UR_n A_\epsilon^{-1}.
\]

**Guard.** If
\[
                     (e-b+1)G_U p^{-4g/m}>E,                              \tag{1}
\]
then the first shell of every \(L_\epsilon\) is exactly
\[
         \bigcup_{j=0}^{e-1}\zeta^j\operatorname{Min}(U,q_m).
                                                                          \tag{2}
\]
In fact no added point has squared length at most \(E\).

**Proof.** Put \(D=\prod_f\mathfrak p_f\bar{\mathfrak p}_f\). Since \(A_\epsilon\) divides \(DR_n\), expand any \(x\in L_\epsilon\) uniquely as \(\sum_{j<e}\zeta^j x_j\), with \(x_j\in UD^{-1}\). The relative trace of \(\zeta^{j-k}\) vanishes for \(0<|j-k|<e\); hence \(q_n(x)=\sum_j q_m(x_j)\). For each nonzero block, \((x_j)(UD^{-1})^{-1}\) is integral. AM–GM on the \(m\) embeddings therefore gives
\[
       q_m(x_j)\ge N(\alpha)^{1/m}|N(x_j)|^{2/m}
                       \ge G_U p^{-4g/m}.                                 \tag{3}
\]

If \(x\notin UR_n\), it has valuation below that of \(UR_n\) at some selected top place. We have \(px\in UR_n\). In the corresponding base fiber, trivialize \(U\) by a local generator at the base prime; the reductions of \(px\) at the \(e\) top places are now scalar elements of \(\mathbb F_p\). At the pole of \(x\) the reduction is nonzero, since the permitted valuation drop is exactly one. At every unselected place in that fiber the reduction is zero. Its support is contained in a cyclic interval of length \(b\), also on the conjugate side because inversion reverses cyclic order. These reduced values are the evaluations at \(r_0\delta^j\) of the polynomial of reduced coefficients of \(px\) in its base blocks. The inverse Fourier transform of values supported on a length-\(b\) interval is, up to nonzero factors in each position, evaluation of a polynomial of degree at most \(b-1\) on the \(e\) distinct powers of \(\delta^{-1}\). That polynomial is nonzero. At least \(e-b+1\) physical blocks of \(x\) are therefore nonzero. Apply (3) and (1). On \(UR_n\), orthogonality forces a minimizer to have a single nonzero block, and this proves (2).

## Allocations for each actual winning profile

Fix the input mask and **any** shortest Hermitian value \(h=\alpha x\bar x\). By (2), \(x=\zeta^j v\) with \(v\in\operatorname{Min}(U,q_m)\), so \(h=\alpha v\bar v\) is already in the base field. Put \(C_v=(v)U^{-1}\). This is integral and
\[
       C_v\bar C_v=(h)(\alpha U\bar U)^{-1}.
\]
At base pair \(f\) let \(c_f\ge0\) be the common valuation of this last ideal at the two places. A different shortest \(v\) with the same \(h\) has the same \(c_f\). Its allocation \(k_f=v_{\mathfrak p_f}(C_v)\) can range only from \(0\) to \(c_f\).

In the upstairs prescribed-norm problem the integral cofactor is
\[
  T_x=(x)L_\epsilon^{-1}=C_vR_n A_\epsilon,\qquad
  T_x\bar T_x=(h)(\alpha L_\epsilon\bar L_\epsilon)^{-1}.
\]
At each of the \(b\) selected pairs in base fiber \(f\), the local norm equation imposes a sum of \(c_f+1\) on the two nonnegative valuations. There are exactly \(c_f+2\) possible allocations at each pair. But a global witness with this profile must have the **same** base valuation \(k_f\) at every lift. Its valuations at the \(P_i\) are precisely \((k_f+\epsilon_i)_i\). Thus at most \(c_f+1\) of the \((c_f+2)^b\) locally allowed tuples occur. Every cofactor generator with this \(h\) is automatically a shortest vector, since \(q_n(x)=\operatorname{Tr}(h)/n\).

Under independent uniform choices at the selected pairs, even allowing all choices elsewhere for free, the fraction that extends to a witness is at most
\[
     \prod_f\frac{c_f+1}{(c_f+2)^b}\ \le\ 2^{-gb}=2^{-t}.                 \tag{4}
\]
Here \((c+2)^2\ge4(c+1)\) and \(b\ge2\); independence between the *globally realized* \(k_f\) is unnecessary. The estimate applies to a chosen winning profile after it is known. It places no restriction on a sampler that chooses allocations using the global arithmetic input. For \(U\bar U=R_m\), one can arrange that a chosen winning profile has \(c_f=0\) throughout. For \(\alpha=1\), \(N C_v=|N v|\le E^{m/2}\), so at most \(m\log E/(2\log p)\) base pairs meet \(C_v\); choose the \(g\) base pairs from the remainder when this leaves sufficient room. Then the fixed profile has exactly one realized pattern on the selected pairs.

## Linear many sites and a growing minimum

For a concrete unconditional scale take \(n=m^4\). There is an absolute constant \(C\ge1\) for which a prime \(2n<p\le n^C\) splitting completely can be found by scanning \(1\bmod 2n\) with primality tests, in polynomial time in \(n\). This uses Linnik's least-prime theorem in just one progression. Choose \(g=\lfloor m/(16C)\rfloor\) and \(b=e/2\). We have \(p^{-4g/m}\ge n^{-1/4}\), while \(E/G_U\le m\) by applying Minkowski's convex body theorem to a cube in orthonormal coordinates. Hence (1) holds for all sufficiently large \(m\), even for an arbitrary base metric. The number of selected reciprocal pairs is \(t=\Theta(n)\). [Linnik's bound, Xylouris](https://arxiv.org/abs/0906.2749)

In particular choose \(U=J/\bar J\) of large canonical minimum, with \(\alpha=1\). Such polynomial-bit unitary ideals exist in every sufficiently large dyadic degree \(m\), with \(G_U=1\) and \(E=\Theta(m)\). This choice is existential; the shell and occupancy proofs require no sampling or efficient generation of a hard base. Since \(N A_\epsilon=p^t\), the normalized squared minimum upstairs equals
\[
       \frac{\mu(L_\epsilon)}{(\det\operatorname{Gram} L_\epsilon)^{1/n}}
                       =\frac E{G_U}\,p^{2t/n}.                           \tag{5}
\]
In the unitary example \(p\,L_\epsilon\bar L_\epsilon\subseteq R_n\) because \(A_\epsilon\) and \(\bar A_\epsilon\) are disjoint and squarefree over \(p\). Multiplying the squared metric by \(p\) gives an integral Gram and leaves (5) unchanged. [Large-minimum canonical unimodular classes](../../IDEAL_CLASS_MINIMUM.md)

## Search from a supplied coefficient chart

In the displayed native coordinates one recovers \(U=L_\epsilon\cap K_m\) by HNF. At each active base prime at least one lift was unselected, and the valuation of a base element is constant across its lifts; hence the intersection has exactly the valuations of \(U\). Computing \((UR_n)L_\epsilon^{-1}\) then returns the mask ideal \(A_\epsilon\). The specified degree identifies the standard base field inside the supplied coefficient chart. For specified \(m\) in the standard coefficient chart, one can check the resulting ideal against the consecutive-interval hypothesis, and check (1) after a base solve. Equivalently, a common upper bound on \(E\) may certify the guard before that solve. Ideal bases, valuations at the polynomial-size split prime, the orientations, and the integer-power comparison in (1) have polynomial bit cost. A claimed base metric can be checked by verifying the block trace formula on the supplied Gram. For the displayed family \(p\) is also recoverable from \(N A_\epsilon=p^t\) by trying \(1\le t\le n/2\) and checking exact roots and primality.

Deterministic exact SVP in the base supplies a witness in \(2^{O(m)}\operatorname{poly}(S)\) bit operations, where \(S\) is the written input size, and (2) lifts it directly. To see a quasipolynomial regime take growing dyadic \(m=\operatorname{polylog}(n)\) dividing dyadic \(n\), with the same \(g,b,p\). The left guard factor \((e-b+1)p^{-4g/m}\) is then at least \(n^{3/4}/(2m)>m\). There are still \(\Theta(n)\) selected pairs and (5) contains the factor \(p^{g/m}=n^{\Omega(1)}\). In particular, taking a canonical unimodular base gives a polynomially growing normalized minimum at quasipolynomial search cost. A general marked Gram presentation may conceal this coefficient chart. The intersection and allocation calculations here use the supplied chart, and (4) is a statement about the independent local readout, not a hardness result for exact SVP. [Deterministic exact SVP, Micciancio and Voulgaris](https://doi.org/10.1137/100811970)

## Relation to previous shell results

The visible-denominator shortest-frame theorem obtains a larger near-linear normalized minimum for a hidden marked presentation, with a probabilistic event on which the complete shell consists of signed axes. Its random denominator bits and its quantum acquisition algorithm concern a different search procedure. Here every mask retains the full shell of a freely chosen base ideal and metric. [Visible denominator shortest frames](../../VISIBLE_DENOMINATOR_SHORTEST_FRAMES.md)

The consecutive-root Vandermonde guard and the resulting fiber-constant valuations have precedents. The shell-rigidity theorem uses fiber constancy of ratios of shortest vectors to distinguish ideal classes; the certified split tower explicitly includes independent fine-site orientations. Here these arguments are applied to arbitrary inherited base shells. Counting all allocations for *each actual winning Hermitian profile* then gives (4), including when the profile has positive cofactor valuation at a selected base pair. [Vandermonde shell rigidity](../../VANDERMONDE_SHELL_RIGIDITY.md) · [Certified split tower and fine-site orientations](../../CERTIFIED_SPLIT_TOWER_SVP.md)
