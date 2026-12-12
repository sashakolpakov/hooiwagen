# Distinct half-field directions arbitrarily near the first minimum

Alexander Kolpakov

This is an independent audit of the strengthened prime-panel argument. First it proves a randomized polynomial-bit transformation from a supplied good canonical ideal. Composing it with the independently checked split-prime class sampler makes the construction unconditional, with high probability, at every sufficiently large dyadic degree in the stated range. The construction neither certifies the good-class condition on each draw nor produces a shortest word. The exponentially many witnesses in the proof are not enumerated by the transformation.

Fix a rational constant \(0<\eta<1\). Let \(n\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(E=\mathbb Q(\zeta_{2n}^2)\), of degree \(m=n/2\). Suppose the supplied fractional ideal \(I\) satisfies \(I\bar I=O_K\), has its canonical coefficient metric \(q\), and belongs to the good classes in the [full-scale profile denominator theorem](AFFORDABLE_PROFILE_DENOMINATOR_AT_FULL_SCALE.md). Also take its minimum to satisfy \(\mu(I)\ge cn\) for a fixed positive constant, as holds simultaneously on the typical ensemble. These are properties of the source, not tests carried out by the transformation.

For \(n\) the least dyadic integer above \((s+2)^A\), with any sufficiently large fixed \(A>6/\eta+6\), the construction below produces a subideal \(L\subseteq I\) and an \(E\)-invariant rational metric \(q'\). With probability \(1-o(1)\), there are at least \(2^s\) distinct \(E\)-lines whose exact section minima are at most
\[
                    (1+n^{-1+\eta})\mu(L,q').                 \tag{1}
\]
Exactly one line contains all global minima. Thus the other \(2^s-1\) section minima are strictly larger than the global minimum. The metric perturbation is computed from the written input without any shortest-vector calls. Viewing \(L\) as an \(O_E\)-module gives ring rank two; the perturbed metric need not preserve the original \(O_K\)-isometry.

## The stronger bound on one line

Write \(\tau(\zeta)=-\zeta\). For a line \(U=wE\) containing \(0\ne w\in I\) with \(q(w)\le n\), set
\[
 J=w^{-1}I\cap E,\qquad D=(w)JO_K I^{-1},\qquad h=w\bar w.
\]
The ideal \(D\) is integral. Both \(J\) and \(\bar J\) are fixed by \(\tau\); they need not equal each other. Since \(I\bar I=O_K\),
\[
 (h/\tau h)O_K=\frac{D\bar D}{\tau(D\bar D)}.
\]
The reduced denominator divides \(\tau(D\bar D)\). The cited theorem therefore gives
\[
 N_KD\ge n^{n/2}e^{-O(n)},\qquad
 \operatorname{covol}(I\cap U)\ge\sqrt{N_KD}
                  \ge n^{n/4}e^{-O(n)}.                       \tag{2}
\]
The covolume inequality is relative AM–GM, with the standard half-field coefficient lattice of covolume one. Explicitly, the restricted metric on \(wJ\) has weight \((h+\tau h)/2\), and its determinant is \(N_EJ\sqrt{N_E((h+\tau h)/2)}\). [Line determinant formula](ORTHOGONAL_LINE_LABEL_RANK.md)

Put \(d_U=\operatorname{covol}(I\cap U)^{1/m}\). Then \(d_U\ge c_0\sqrt n\). The determinant-one lattice \((I\cap U)/d_U\) is stable: a proper first destabilizing canonical-filtration subspace would be invariant under the irreducible isometry given by \(\zeta^2\). The reverse Minkowski theorem with \(t_m=10(\log m+2)\) gives, for each fixed \(C>0\),
\[
 \#\{x\in I\cap U:q(x)\le Cn\}
 \le\frac32\exp(\pi t_m^2 Cn/d_U^2)
 \le L_C(n):=\exp(O_C(\log^2n)).                              \tag{3}
\]
This uses the existence of a word on the line through \(n\), not just through \(Cn\), to invoke the denominator theorem. In particular every line selected below qualifies. [Regev–Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Relative prime guards avoid a height dependence

Set \(Y=2^{4s}\) and \(T=\lfloor n/(s+2)^3\rfloor\). Sample \(T\) panels of \(s\) independent split primes \(p\in[Y,2Y]\), each with a uniformly sampled primitive \(2n\)-th root \(u\) modulo \(p\). Let \(\mathfrak p=(p,\zeta-u)\). Use **relative products**
\[
 I_0=I,\qquad I_{j+1}=I_j\prod_{i=1}^s\mathfrak p_{j,i}.       \tag{4}
\]
Each guard has index \(p\), even if the supplied fractional ideal has a denominator at that prime. In coordinates of the original basis, if \(B_j\) spans \(I_j\) and \(J_K\) is the mark, a guard is the column HNF of
\[
                    [\,pB_j\mid(J_K-uI_n)B_j\,].             \tag{5}
\]
For every nonzero \(x\in I\), its relative cofactor is integral and
\[
 C_x=[I:O_Kx]=N_K((x)I^{-1})=|N_{K/\mathbb Q}x|\in\mathbb Z_{>0}.
\]
Here \(N_KI=1\). Through \(q(x)\le n\), AM–GM gives \(C_x\le n^{n/2}\), independently of the written height or denominators. In the original integer basis this same integer is
\[
             C_x=|\det(x,J_Kx,\ldots,J_K^{n-1}x)|.             \tag{6}
\]
Membership in \(I_j\mathfrak p_{j,i}\) forces \(p_{j,i}\mid C_x\).

The total relative index is at most \((2Y)^{Ts}=\exp(O(n/s))\). Minkowski's ball bound, applied to the actual fractional lattice, gives
\[
             \mu(I_T)\le(2/(\pi e)+o(1))n<n.                 \tag{7}
\]
The coefficient-cube collision argument for a sublattice of \(\mathbb Z^n\) is not used. For a uniformly chosen stage \(j\), telescoping \(\log\mu(I_j)\) gives
\[
 \Pr\big[\mu(I_{j+1})>(1+\tfrac12 n^{-1+\eta})\mu(I_j)\big]
                       =O(s^3/n^\eta)=o(1),                  \tag{8}
\]
since \(\mu(I_0)\ge cn\) and the total logarithmic ratio is bounded.

## An input-computed perturbation and fresh-prime avoidance

Take \(L=I_j\). Before using its current panel, compute an \(E\)-invariant positive semidefinite integral quadratic form \(D_0\) in its written coordinates that separates tied words on different \(E\)-lines through \(4n\). One explicit construction is
\[
 M_x=\sum_{a=0}^{m-1}J_E^a x(J_E^a x)^t,
 \quad d_\lambda(x)=\lambda^tM_x\lambda,
 \quad \lambda\in\{e_i,e_i+e_k:i<k\}.                         \tag{9}
\]
The probes recover all entries of \(M_x\); its real range is the real span of \(Ex\). An inverse-Gram bound gives a polynomial-bit bound for all nonnegative integer digits \(d_\lambda(x)\) through \(4n\). Encode the digits in a larger integer base to obtain \(D_0\). Choose a positive rational \(\delta\) so that
\[
                 0\le\delta D_0(x)<1/(10n^2)
                         \quad(q(x)\le4n),\qquad q'=q+\delta D_0.
\]
The original canonical form is integral on \(I\), hence on \(L\). This perturbation preserves its first integer grade and isolates one winning \(E\)-line. Positivity prevents words outside the cap from moving down. All matrix operations and coefficient lengths are polynomial in the input length and \(n\). [Related line isolation and prime transport](FIELD_LINE_COMPONENTS_OF_SHORT_FREQUENCY_MOVES.md)

For every \(S\subseteq[s]\), let \(w_S\) minimize \(q'\) on
\(L_S=I_j\prod_{i\in S}\mathfrak p_{j,i}\), with a fixed tie rule depending only on this ideal and the prefix. These are mathematical witnesses, not calls made by the construction. Equations (7)–(8) and the perturbation bound give \(q(w_S)<n\) and (1) for large \(n\). Let \(U_S=Ew_S\).

Fix \(j\), its prefix, and the current prime data indexed by \(S\). The whole finite set
\[
        \mathcal W_S=\{0\ne x\in I\cap U_S:q(x)\le n\}
\]
is then fixed and has at most \(L_1(n)\) elements by (3). Each unselected rational prime is still fresh. The progression contains \(\gg Y/(n\log Y)\) primes, whereas a fixed \(C_x\le n^{n/2}\) has at most \(O(n\log n/\log Y)\) prime divisors in the window. Consequently
\[
 \Pr[\exists S,\ i\notin S,\ x\in\mathcal W_S:p_{j,i}\mid C_x]
 \le s2^s L_1(n)\,O(n^2\log n)/Y=o(1).                       \tag{10}
\]
Apply this calculation before conditioning on the good-stage event or rejecting duplicate primes. Their failure probabilities are then added separately. No list of \(\mathcal W_S\) is computed.

If \(S\ne S'\), orient the pair so that \(i\in S'\setminus S\). The word \(w_{S'}\) has \(p_{j,i}\mid C_{w_{S'}}\), so (10) forbids \(w_{S'}\in U_S\). All \(2^s\) lines are different. The line \(U_\varnothing\) contains all global minima of \(q'\). The exact nonzero minimum on each other section \(L\cap U_S\) is therefore strictly larger, and is at most \(q'(w_S)\). Optimization within a line may remove its selected norm divisors; this does not affect the argument.

## Removing the advice for the starting class

The [split-prime unitary class sampler](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md) supplies the starting ideal unconditionally. At \(X=2^{n^5}\), sample a uniform split rational prime in \((X,2X]\) and a uniform degree-one prime \(P\) above it; return \(I=P/\bar P\). The law of its class has relative error \(O(e^{-c n^2})\) from uniform on \((1-\mathrm{conj})\mathrm{Cl}(K)\). The sampler has expected polynomial bit cost. Consequently the base properties used here hold with probability \(1-e^{-\Omega(n)}\), which is added to the panel's failure probability.

The decisive source is Thorner–Zaman's Theorem 1.4 with the full abelian group of the Hilbert class field: its range involves \(D_K n^n\), with finite conductor norm one, rather than the Hilbert class field discriminant. The sampler note checks the interval normalization, higher-degree primes, and the common exceptional term using odd class number. This is a class-distribution statement, not a bound supplying a prime numerically below \(n^2\). [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

There is an optional deterministic reduction of the written height. LLL on \(P^{-1}\), in the ordinary coefficient norm, returns \(t\ne0\) with
\[
 \|t\|\le2^{(n-1)/4}p^{-1/n},\qquad
 J=tP\subset O_K,\qquad d=N_KJ\le2^{n(n-1)/4}.
\]
The last inequality is embedding AM–GM. Replace \(I\) by
\(I'=J/\bar J=(t/\bar t)I\). This is a canonical isometry and preserves its ideal class. Since \(dO_K\subseteq J\subseteq O_K\),
\[
                         d^2O_K\subseteq dI'\subseteq O_K.
\]
An HNF basis of \(dI'\), with common denominator \(d\), therefore has \(O(n^2)\) bits per coefficient. This preprocessing uses no class-group oracle, preserves all the required geometric properties, and is polynomial in the sampled input length.

## Costs and limits

The progression-prime and root samplers, bounded trial counts and collision analysis are those of the [near-first prime-panel construction](NEAR_FIRST_NORM_DIVISIBILITY.md). There are \(Ts\) guards of \(O(s)\)-bit primes. Sampling failures can be charged to a polynomial cutoff; all ideal products, HNF operations and the perturbation have polynomial bit cost, including the written input length. The analysis of (10) does not pay that length in its probability bound. No shortest-vector oracle or enumeration of the \(2^s\) subsets is used in preparing the instance.

The composition now supplies the input uniformly without typical-class advice or a prime-supply conjecture. It does not certify success on each output. Nor does the line count lower-bound an algorithm that jointly selects a direction using the complete Gram. It does show that exhaustive completion of these distinct near-first directions has super-quasipolynomial output, even when every named section is granted an exact optimizer. No new numerical experiments or manuscript-release changes accompany this audit.
