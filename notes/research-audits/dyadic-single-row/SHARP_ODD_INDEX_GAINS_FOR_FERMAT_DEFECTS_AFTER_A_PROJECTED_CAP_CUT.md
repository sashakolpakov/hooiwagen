# Sharp odd-index gains for Fermat defects after a projected cap cut

Let \(R=\mathbb Z[\zeta]\) for a primitive \(2n\)-th root, with \(n\ge4\) dyadic. Write \(K=\mathbb Q(\zeta)\), \(\sigma_h\zeta=\zeta^h\), and \(D_h(x)=(x^h-\sigma_hx)/h\) for \(h=3,5\). A cap cut on an original unary ideal can increase the index of the ideal of defect values by the **\((h+1)\)-st power** of the source index. This is the sharp upper bound when the index is supported on rational primes greater than \(h\). The family below attains it for both defects. For the same original words, metric on defect values and center, the smaller domain changes the complete scalar-ball test from missing every first to covering every first. The original normalized squared minimum can grow as a power of \(n\).

## Exact local law, including an affine shift

For a fractional ideal \(I\) and \(a\in K\), put
\[
 V_a(I)=\sum_{y\in I} R\big(D_h(a+y)-D_h(a)\big).
\]
For every \(\mathfrak l\) of rational characteristic \(\ell>h\),
\[
 V_a(I)_{\mathfrak l}
 =\big(\sigma_h I + I\,(I+(a))^{h-1}\big)_{\mathfrak l}.
 \tag{1}
\]
Expand the difference at \(ty\) as a polynomial in \(t\), with zero constant. Interpolation at \(t=1,\ldots,h\) separates the coefficients locally because the Vandermonde determinant and these integers are units. At degrees \(j=2,\ldots,h\) the coefficients generate \(a^{h-j}I^j\): the binomial scalars are units, and some \(y\) attains the local valuation of \(I\). For the linear term compare \(y,\zeta y\). Multiplying the first row by \(\zeta^h\) and subtracting separates \(a^{h-1}y\), because \(\zeta-\zeta^h\) is a unit away from two. The same row then supplies \(\sigma_h y\). Evaluation gives the reverse inclusion. Normalizing the output by \(\sigma_h^{-1}\) transports the identity and preserves unweighted lengths and indices. The unshifted two-defect interpolation and dyadic congruences were derived in the [joint Fermat module](THE_JOINT_MODULE_AND_LOCAL_DIGITS_OF_TWO_FERMAT_DEFECTS.md).

Suppose \(0\ne J\subset I\), and put \(D=JI^{-1}\). At \(\mathfrak l\) as in (1), writing \(v=v_{\mathfrak l}\), the second summand's valuation is \(v(I)+(h-1)\min(v(I),v(a))\), with \(v(0)=+\infty\). It increases by at most \(hv(D)\) under the cut. The first summand's valuation increases by \(v(\sigma_hD)\). Their minimum therefore increases by at most \(hv(D)+v(\sigma_h D)\). At every rational \(\ell\) coprime to \([I:J]\), the source lattices have the same \(\ell\)-adic closure, simultaneously at all places above \(\ell\). Continuity gives identical localized difference ideals there, including at \(\ell=h\). Consequently, if all prime divisors of \([I:J]\) exceed \(h\), then
\[
                    [V_a(I):V_a(J)]\ \le\ [I:J]^{h+1}.
 \tag{2}
\]
For example, cutting \(R\) to a single \(P\) with characteristic greater than \(h\) and \(\sigma_hP\ne P\) leaves the entire unshifted value ideal unchanged: \(P^h,\sigma_hP\) have disjoint support. Removing a pole can give a different result at those same two places. The actual difference ideal on a written additive source can also be computed in polynomial bit time at these fixed degrees by ordinary multivariate Newton evaluations followed by taking the \(R\)-span. This allows rational coordinates and denominators. [Attained-source value-module and scalar-ball method](POLYNOMIAL_VALUE_IDEALS_ON_ORDINARY_AFFINE_SOURCES_AND_SCALAR_BALL_READOUT.md)

## A computed cut and the two origin balls

Take \(32\mid n\), \(p=193\), and a prime \(P\) extended from any degree-one prime \(\mathfrak p\) above \(p\) in the standard degree-32 subfield. As \(v_2(193-1)=6\), the order of \(193\bmod 2n\) is \(e=n/32\). Thus \(P=\mathfrak pR\) is prime with \(NP=193^e\), while \(\sigma_3P\ne P\) and \(\sigma_5P\ne P\) by complete splitting below. Let \(g=1+i\), \(I=gP^{-1}\), and first use the coefficient norm \(q_0(y)=\operatorname{Tr}(y\bar y)/n\). The word \(g\) supplies the cap two.

At degree 32 every nonintegral \(z\in\mathfrak p^{-1}\) has denominator norm 193 and \(q_0(z)\ge32/(4\log_2 193)>1\). Hence the ball of \(g\mathfrak p^{-1}\) through two consists of zero and \(g\) times the signed coefficient axes. Its integral span is \(gR_{32}\). One exact CVP per parity class computes that span at fixed ordinary dimension. Complete lower enumeration also has constant cost at this fixed numerical reference. The upper power packets are independent copies of the attained lower ideal, with additive energies. The cut retaining the full upper ball is \(J=gR\), of index \(193^e\), and its nonzero words through two are exactly \(g\xi\) for \(\xi^{2n}=1\). At \(n=32\) the lower test itself gives the result. Both the prime ideal \(P\) and the original ideal \(I=gP^{-1}\) are nonprincipal: if \(P=(u)\), the word \(u/\bar u\) has coefficient norm one and denominator \(\bar P\), contradicting \(n/(4\log_2 NP)>1\). This uses the [sharp denominator inequality](../../SHARP_DENOMINATOR_ENERGY_GAP.md) and the [actual projected-cap ideal operation](THE_READING_DIMENSION_FOR_A_PROPER_PROJECTED_CAP_IDEAL.md).

At every first the raw defects are
\[
                 D_3(g\xi)=-\bar g\,\xi^3,\qquad
                 D_5(g\xi)=-g\,\xi^5 .
\]
Indeed \(g^3=-2\bar g,\ g^5=-4g,\ \sigma_3g=\bar g,\ \sigma_5g=g\). These values have squared coefficient norm two and generate \((g)\). On \(J=gR\) every value is integral by Frobenius and is divisible by \(g\) at the dyadic place, where \(h\) is a unit. Thus \(V_0(J)=(g)\). On \(I\) its localizations agree with those on \(J\) away from 193. Formula (1) at 193 gives
\[
          V_0(I)=(g)P^{-h}(\sigma_hP)^{-1},\qquad
          [V_0(I):V_0(J)]=[I:J]^{h+1}.
\]
In the value metric \(q_0\) the squared determinant scale of \(V_0(I)\) is \(2\cdot193^{-2(h+1)/32}\), and that of \(V_0(J)\) is two. Since \(193^{1/4}>14/5\), every original first's value lies strictly outside the \((14/5)\)-scale origin ball before the cut, for either \(h\). Afterwards either complete origin ball contains the values of **all** firsts. Apply the [complete scalar origin-ball algorithm](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md), then the [one-value polynomial inverse](ONE_COMPLEX_FERMAT_DEFECT_HAS_A_DETERMINISTIC_POLYNOMIAL_INVERSE.md) on \(J\subset R\), and filter in the original ideal and metric. The work is bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) including all candidate inversions, original checks and the fixed-degree cap computation. This comparison concerns the named origin certificate; the packet argument also gives a direct solver on this family.

For a globally integral encoding even before the cut, put \(u=193y\) and use
\[
  \frac{u^h-193^{h-1}\sigma_hu}{h}
  =193^hD_h(y)
  =D_h(u)-\frac{193^{h-1}-1}{h}\sigma_hu .
\]
Its values on \(R\) are integral, and both the value norms squared and the determinant scales are multiplied by \(193^{2h}\). For inversion on the unrestricted fractional domain, clear the displayed equation. The ordinary Jacobian modulo \(h\) is \(-193^{h-1}\sigma_h\), invertible. At auxiliary primes \(r\equiv h\bmod 2n\), \(r>193\), the residue univariate is nonzero of degree \(r\). The determinant bound, both field lists, unique lifting and bounded false trials follow from the one-value inverse with this fixed multiplier. A binary house bound follows from a maximal embedding of the monic equation or from an original cap and positive Gram.

## Growing normalized original grade and hidden marked bases

Keep the ideals and the unweighted value metric above. For \(b=32,64,\ldots,n\) use \(\eta_b=\zeta^{n/b}\) in degree \(b\). Start with \(\alpha_{32}=1\) and set
\[
        \alpha_{2b}=\alpha_b\big(1+(\eta_{2b}+\bar\eta_{2b})/8\big).
\]
Use \(q_{\alpha_n}(y)=\operatorname{Tr}(\alpha_n y\bar y)/n\) for the **original** metric. At every half-field split both arm restrictions are \(q_{\alpha_b}\), since the new factor has relative mean one. In the cross pairing only its nonconstant part contributes, with modulus at most \(1/4\). Cauchy–Schwarz bounds the mixed energy below by \(A+B-\tfrac12\sqrt{AB}\ge\tfrac34(A+B)\), where \(A,B\) are the restricted energies. Both attained arms are copies of \(g(\mathfrak pR_b)^{-1}\). Induction from degree 32 shows that the minimum at every stage is two, every word with two nonzero arms has cost at least three, and every cap-two word is a pure packet at each split. Thus the one lower hull and its rotations give \(gR\) as the actual upper cap span. This uses the restricted arm metric once purity has been established. A whole-space quotient ellipsoid over many upper levels need not give that lower cap. [Packet-energy and multiplicative determinant precedent](CAP_LOCAL_PACKET_ENERGY_DOWN_THE_FIELD_TOWER.md)

Pairing \(\eta_{2b}\) with \(-\eta_{2b}\) gives the mean logarithm of the new factor as \(\tfrac12\operatorname{av}\log(1-(\eta_{2b}+\bar\eta_{2b})^2/64)\le-1/64\), since the mean of the squared real sum is two. Hence \(\operatorname{GM}(\alpha_n)\le(n/32)^{-1/(64\log 2)}\). The squared determinant scale of the original \(I\) is \(2\cdot193^{-1/16}\operatorname{GM}(\alpha_n)\), giving a polynomially growing normalized original minimum with the same strict two defect-ball comparisons. The \(O(\log n)\) public factors yield coefficients of polynomial bit height. This example uses a weighted source and requires no unimodularity.

For recognition from a rational Gram and a specified compatible cyclotomic mark at unary native rank, the reference family just defined is public. Try its two weights and every degree-one root at 193 below (at most 32). Extract the cyclic field chart \(I',\alpha'\) by rational linear algebra. For rational overall squared scaling, first recover the candidate positive scale \(\lambda\) by the rational \(n\)-th root of the ratio of ordinary Gram determinants, rejecting a nonpower. Compute and test a prescribed generator \(v\) of \(I'/I\) satisfying \(v\bar v=\lambda\alpha_n/\alpha'\), using \(1\) in place of \(\alpha_n\) in the constant-weight model. Check the ideal norm identity before invoking prescribed generation and verify the transported Gram and integral lattices afterwards. A successful map transports the complete computation, cap and ties. The constantly many false reference trials have polynomial bit cost. This establishes coverage for arbitrary marked presentations of these specified reference models. [Reference recognition by prescribed generation](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#ordinary-class-and-acquisition-from-the-input)
