# Pricing real value residues above the fixed determinant radius

Alexander Kolpakov

Let \(I\) be a unary ideal lattice over \(R=O_K=\mathbb Z[\zeta_{2n}]\), with \(n\ge4\) dyadic, arbitrary positive rational invariant metric \(q(w)=\mathrm{av}(\alpha w\bar w)\), and squared determinant scale \(g\). Let \(\beta\) be the written input length. Fix rational \(u>0,\ 1<T<\sqrt2\), and
\[
 1<C<\min\{2,c(u)T^{u/(1+u)}\},\qquad
 c(u)=\sqrt{\mathrm e}(1+u)^{(1-u)/2}u^{u^2/(2(1+u))}.
\]
For a cap \(B\) write \(\kappa=B/g\). There is an input-only, bounded-error quantum algorithm for finding one word \(0<q(w)\le B\), or deciding emptiness, in
\[
 2^{O_{u,T,C}(\log^2(2n))}\operatorname{poly}(\beta)
       \max(1,\kappa/C)^{(1+u)n/4}.                              \tag{1}
\]
An exact shortest word has the same expected time bound with \(\kappa=\mu(I)/g\). The algorithm works above two as well as below it. For example \(u=9/10,\ T=1.41421,\ C=1.96167\) are valid. One can take the better of (1) and the earlier bound with exponent \(n/4\) and denominator any fixed constant below \(\sqrt{\mathrm e}\). The large-radius assertion concerns one optimizing word; expanding every word has an additional output cost. [Fixed-radius theorem and rational constant certificate](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md) · [Earlier weighted projective bound](WEIGHTED_PROJECTIVE_PREFIX_DESCENT.md)

## A scalar coset with the original unshifted norm

Put \(m=n/2,\ E=K^+,\ V=\alpha N_{K/E}(I)\). For \(w\ne0\) its value \(b=\alpha w\bar w\in V\) is totally positive, and \(t=\operatorname{GM}(b)/g=(N_K((w)/I))^{1/m}\) lies in \([1,\kappa]\) through the cap. These identities hold for fractional ideals. Let \(\mathfrak p\) be the unique prime above two in \(O_E\), of norm two. To search one of the \(2^h\) additive cosets \(r+V'\) in \(V\), with \(V'=\mathfrak p^h V\), use the \(O_K\)-polynomial module
\[
  M_r=\sum_{j=0}^k (V'O_K)^{-j}(Z-r)^j .
\]
The lift \(r\in V\) and all cosets can be indexed by ordinary Smith form. For \(b\) in the named coset every evaluation is integral, regardless of the denominator of \(V\) or the selected lift. On this module use the **unshifted** degree-\(k\) Laguerre Gram of the original value search with cap \(B\) and parameter \(a=uk\in\mathbb Z\). Translation has determinant one. Since \(N_K(V'O_K)/N_K(VO_K)=2^{2h}\), its squared normalized determinant gains precisely the factor \(2^{-hk/m}\) relative to the original module. The squared bound on the geometric mean of point evaluation gains \(t^{-a}\) relative to using just \(\operatorname{GM}(b)\ge g\). The evaluation target remains \(O_K\), of squared scale one. [Finite Laguerre determinant and evaluation criterion](../../TRACE_BOUND_EXACT_SVP.md#recovering-positive-values-from-a-fractional-ideal)

For \(s\le t\), let \(H=\max(1,\kappa/C)\). Choose the least integer \(h\ge0\) with
\[
           2^{h/m}\ \ge\ H^{1+u}(T/s)^u.                         \tag{2}
\]
The two gains give an upper bound for the sufficient determinant test that is uniform in \(\kappa,s,h\). Indeed \(\kappa^{1+u}2^{-h/m}s^{-u}\le C^{1+u}T^{-u}<c(u)^{1+u}\). The finite Laguerre bound differs from its limiting \(k\)-th root by a factor tending to one that depends only on \(u,k\). A sufficiently large **fixed** \(k\), a multiple of the denominator of \(u\), therefore works on every such trial. Compute the first canonical term and factor one nonzero polynomial. Every eligible scalar in this coset is a root; test each of the at most \(k\) roots for reality, positivity, membership in \(V\), its mean and its norm bin. Freezing the monomial evaluation at \(b-r\) in the old metric would instead lose the positivity and mean estimates used here.

## Completion and search costs

For \(t\le T\), find the real directions from the input by the bounded phase list. On each resulting real line start the real-circle descent with the same physical cap. Choose \(C<c_R<2\). At a subsequent real parent of degree \(2d\) enumerate projective prefixes over its real subfield of degree \(d\) as in the weighted projective method. The inverse image of a projective point modulo \(\mathfrak p^j\) has index \(2^j\); it keeps the entire sought saturated line at its matching point. Its squared ambient scale increases by \(2^{j/d}\). The real-circle binary-form result thereby suffices at \(j=\lceil d\log_2^+(g_{\rm child}/(c_R g_{\rm parent}))\rceil\). The intrinsic scale \(g^*=g_{\rm parent}/g(O_{\rm parent})\) is nondecreasing down the true real path, starts at least \(g\), and ends at most \(B\). The integer-ring scales decrease. Thus the sum of these budgets is at most \(O(\log n)+(n/4)\log_2^+(\kappa/c_R)\). Indeed the ordinary ratios are at most the corresponding \(g^*\) ratios, each latter ratio is at least one, and their product is at most \(\kappa\). Encoding the weak composition of bits, the two projective charts and the bounded number of form roots costs \(O(\log^2(2n))\) extra bits for \(\kappa\le n+1\). Amplification over the resulting paths gives a cost factor \(\max(1,\kappa/c_R)^{n/8}\), bounded by (1). An integer multiple on the rational leaf is priced by its signed primitive generator. [Phase list](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md) · [Real-circle descent](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#real-binary-forms-in-the-inherited-metric) · [Quantum path search and canonical outputs](WEIGHTED_PROJECTIVE_PREFIX_DESCENT.md#choosing-the-budget-from-the-cap-and-finding-the-unknown-minimum)

For \(t>T\), partition \([T,\kappa]\) using lower endpoints \(s=T(1+1/n)^j\); include the upper endpoint of the final bin. There are \(O(1+n\log(2+\kappa))\) bins. Run (2) on each. Fix \(\max(C,T)<\eta<2\). For a named value with \(t\le\eta\), prescribed-norm completion costs quasipolynomial time. For \(t>\eta\), factor the integral ideal \((b/\alpha)/(I\bar I)\) and try every allocation to an ideal \(\mathfrak a\) with \(\mathfrak a\bar{\mathfrak a}=(b/\alpha)/(I\bar I)\). A conjugation-fixed prime forces its half exponent, including at two. A remaining conjugate pair with common exponent \(e\) gives \(e+1\) choices, and its prime norm is at least \(2n+1\) by the order of the reduced root of unity. The full allocation count is at most
\[
              t^{m/\log_2(2n+1)} ,
\]
using \(e+1\le2^e\) and \(N\mathfrak a=t^m\). Test \(I\mathfrak a\) for a generator of absolute square \(b/\alpha\); every returned word is checked in the original metric. The weighted allocation bound includes failed choices. [Completion below two](../../DYADIC_NORM_COMPLETION.md) · [Allocation count, forced primes and bit cost](../../NORM_COMPLETION_TRANSITION.md#buying-a-margin-with-prime-allocations)

At a given bin, searching the \(2^h\) cosets takes \(O(2^{h/2})\) times the worst permitted completion cost in that bin, up to polynomial and quasipolynomial factors. On an accepting coset, truncate certified randomized subroutines with constant total success probability, amplifying over the charged allocations as necessary. Their circuit can be run coherently and reversed. Amplify the joint flag for a verified physical word; on an empty cap it always vanishes. There is no requirement to precompute the scalar roots at other labels.

To see the uniform cost, first consider \(t>\eta\) and \(H^{1+u}(T/s)^u\ge1\). Relative to \(H^{(1+u)m/2}\), the coset cost saves \((s/T)^{um/2}\) up to a constant. This pays the entire allocation count for all sufficiently large \(n\), including using \(t\le s(1+1/n)\) as a uniform bound. In fact \(\log t/\log(s/T)\) is bounded uniformly for \(t>\eta\). If the expression in (2) is below one, then \(h=0\) and \(\kappa\ge t>\eta>C\); now \(\log(t)/\log(\kappa/C)\) is uniformly bounded, and the same allocation count fits \(H^{(1+u)m/2}\). A bin straddling \(\eta\) uses the larger of the two cost bounds. For \(t\le\eta\) completion already fits the quasipolynomial factor. Finitely many small dimensions use ordinary exact SVP. For decision one may clamp large caps at the Hermite bound \(ng\). An integral rescaling and exact rational-power comparisons implement (2) with polynomial written heights.

For optimization, try \(\lfloor Cg\,2^{j/m}\rfloor\) for increasing integers \(j\), checking witnesses and then bisecting below the detected cap. Independent trials with fixed sufficiently small miss probability pay for the geometric increase \(2^{(1+u)/2}\) per extra stage. At the public Hermite cap repeat until detection. Bisection with amplified verified tests gives total bounded error and polynomial bit overhead. This proves (1) at the true minimum. At \(n=2\) Gaussian reduction suffices.

## Where the larger constant helps

Writing only the leading base raised to \(n/4\), (1) gives \((\kappa/C)^{1+u}\) above \(C\). As \(u\downarrow0\), the logarithmic derivative of \(c(u)^{1+u}T^u/\kappa^u\) tends to \(1+\log T-\log\kappa\). Thus for each fixed \(\sqrt{\mathrm e}<\kappa<\mathrm e\sqrt2\) one may choose fixed rational \(T,u,C\) giving a strictly smaller leading base than \(\kappa/\sqrt{\mathrm e}\); this includes caps above two. At \(\kappa=2\) the displayed rational parameters yield base \((2/1.96167)^{1.9}<1.038\). The constants in the quasipolynomial prefactor depend on the chosen fixed parameters.

The projective preimages in the earlier general theorem have rank two over the lower field even when the original lattice is unary. They need a list of low-determinant lines and may have lost the upper ring's action. The unary fixed-cap theorem cannot simply replace the intrinsic rank-two theorem on those preimages. The earlier index decoder likewise uses affine physical targets. The translated modules above instead price an additive condition on a Hermitian **value**, while exact physical completions are paid separately.

Even the existence of a proper unary subideal preserving a winner fails at growing normalized minimum. On \(R_D\), with standard dyadic fields of degree \(D\), put \(F_2=1,\ F_D=(a+\zeta_{2D})F_{D/2}\) for fixed integer \(a\ge4\), and use \(q_D(x)=q_0(F_Dx)\). Writing \(x=x_0+\zeta_{2D}x_1\) over the half-field, any two nonzero blocks cost at least \(2(a-1)^2\mu_{D/2}>(a^2+1)\mu_{D/2}\). Each pure block costs \((a^2+1)q_{D/2}(x_j)\). Every minimizing input is therefore a signed monomial unit. Meanwhile \(g_D=(a^D+1)^{2/D}g_{D/2}\), so \(\mu_D/g_D=\Theta_a(D^{\log_2(1+a^{-2})})\). No proper subideal of \(R_D\) contains any of these winners. This example leaves open changes of metric or other maps that transport a different optimizer back to the source. [Tower product construction](WEIGHTED_PROJECTIVE_PREFIX_DESCENT.md#a-growing-normalized-minimum-with-one-expensive-lower-edge)

## Costs after Frobenius interpolation

The fixed-chain bounds give an unconditional exact unary search with the two alternatives
\[
 2^{O(\log^2(2n))}\operatorname{poly}(\beta)
 \min\left\{\max(1,\kappa/(5/2))^{2n/5},
             \ \max(1,\kappa/(9/4))^{n/4}\right\},
 \qquad \kappa=\mu/g(I),
\]
in bounded-error expected quantum time. These are costs for one minimum. The fixed-cap theorem lists the entire short ball. [Frobenius scalar and projective bounds](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

For the first alternative use the preceding value-bin proof with \(u=3/5,\ T=33/20,\ C=5/2\) and chain length 32. In a named coset use translated coefficient modules for the conjugates of \(r+V'\). Keep the archimedean metric on the original variables. At three, local coordinates of \(b-r\) in \(V'\) and their consecutive conjugates still satisfy the cube relations. Translation has determinant one. The \(2^h\) index gains \(2^{-32hk/m}\) in squared determinant at degree \(k\), independently of the gain at three. The same budget (2) therefore makes the fixed scalar test strict by the \(5/2\) certificate. At the reading prime recover \(b\) from its residue using the original value ideal \(V\), retaining the named coset in the final checks. Choose the prime above \(2\mathrm e B/g(I)\) as well as the fixed degree. One-word decision can clamp the cap at \(ng(I)\), so the prime and the number of reported roots are still polynomial in \(n\).

For the small geometric mean branch take \(C<c_R<2\cdot3^{31/108}\). Polynomially many projective roots at each node use \(O(\log^2(2n))\) bits to encode a logarithmic path. For the large geometric mean branch fix \(5/2<\eta<2\cdot3^{31/108}\). Midpoint completion prices all values through \(\eta\); above \(\eta\) the same bin savings pay for the prime allocations. Substitution of \(u=3/5\) in the stage and bisection proof gives \(2n/5\) in the exponent. [Midpoint completion](PRESCRIBED_NORM_FROM_MIDPOINT_PHASES.md) · [Real projective search](REAL_PROJECTIVE_FROBENIUS_CIRCLE_DESCENT.md)

For the second alternative use the ordinary complex conductor tower with the intrinsic projective line bound \(c=9/4\). The product of successive unary scale ratios gives a budget of \(O(\log n)+(n/2)\log_2^+(\kappa/c)\) projective bits as before, plus \(O(\log^2(2n))\) bits for the new root indices. Amplitude amplification gives the exponent \(n/4\). For an initial ring-rank-two input \(P\), prepend its binary edge of lower degree \(n\), taking \(s_1(P)\) as the initial squared scale for budgeting. The ambient scale and every first child's scale are at least \(s_1(P)\). All subsequent unary scale ratios are at least one. The same product bound gives the unconditional rank-two search cost
\[
  2^{O(\log^2(2n))}\operatorname{poly}(\beta)
       \max\big(1,\mu/((9/4)s_1(P))\big)^{n/2}.
\]
For stage search a public upper bound is \(2n\,s_1(P)\) by Hermite's inequality on a first canonical sublattice attaining \(s_1(P)\). [Projective prefix encoding, stages and unknown minimum](WEIGHTED_PROJECTIVE_PREFIX_DESCENT.md#choosing-the-budget-from-the-cap-and-finding-the-unknown-minimum)
