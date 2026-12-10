# Galois ratios on a sampled inverse prime

At a regular split place, a short list of correct ratios \(\gamma y/y\) can identify a minimum of a unary inverse prime ideal. For sufficiently tall sampled primes, with probability arbitrarily close to one, every minimum misses **all** ratios of bounded power-basis height already at the first residue digit. A stronger test allows bounded-degree rational functions of the sampled generator and all its Galois conjugates, with bounded coefficients selected after sampling. Any first-digit hit in that family reveals an exact Galois equation for an original shortest word, by specializing one formal variable to zero. At precision one more than the degree, the identity holds without specialization. The conclusions concern the stated menus. The one-digit and higher-precision questions arose in discussion with Trace. [Direct inverse-prime compilation](UNARY_SVP_ON_A_KNOWN_FOUR_LANE_PLANE.md) · [Conditional probability for the narrow sampler](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md#probability-for-the-narrow-sampler)

## The menu and the source bounds

Let \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb QR\), \(G=\operatorname{Gal}(K/\mathbb Q)\), for dyadic \(n\ge 4\). Fix a written fractional ideal \(I\), a totally positive source weight \(\alpha\), and an achieved squared upper bound \(B_0\) in the normalized trace metric. Choose a grade-gap tolerance \(\rho>1\) close enough that the narrow sampler on \(I^{-1},\alpha^{-1}\) returns \(D=dI^{-1}\) with
\[
 q=ND\in[X,2X],\qquad
 \operatorname{spread}(|d|^2\alpha)\le\rho .
\]
Here \(q\) is a split rational prime and \(d\in I\). Every shortest \(y\) of \(D^{-1}\) is \(w/d\) for a shortest source word \(w\). For instance, after clearing the input Gram denominator it suffices to take \(\rho^2 B_0<B_0+1\). Write \(W\ge\max(1,\sqrt{nB_0/\min_\sigma\sigma\alpha})\). Each such \(w\) has house at most \(W\). There are at most \(3^n\) shortest source words, by reduction modulo \(3I\) and the triangle inequality.

Take a positive integer \(e\) with \(eI\subset R\), and a rational \(C\ge\max(1,2(NI)^{1/n}\sqrt{\rho\,\operatorname{GM}(\alpha)/\min_\sigma\sigma\alpha})\). From \(|N d|=q NI\) and the archimedean spread, \(\operatorname{house}(d)\le CX^{1/n}\). Let \(P_I\) be the rational power-basis matrix of an integral basis of the lattice \(I\), and take \(R_0\ge\max(1,C\|P_I^{-1}\|_\infty)\). The coefficients of \(d\) in that lattice basis are integers of magnitude at most \(R_0X^{1/n}\), since a power-basis coefficient is bounded by the house via Fourier inversion. These constants have logarithms polynomial in the original written size and the accuracy in bits. Outward rational bounds suffice.

Fix \(k\ge0\). Let \(P,Q\) be nonzero polynomials of total degree at most \(k\) in independent formal variables \(Z_\eta\), \(\eta\in G\). Their coefficients are in \(R\) with all power-basis coordinates bounded by the integer \(H\ge1\). Write \(P(d),Q(d)\) for evaluation at \(Z_\eta=\eta d\). A ratio trial is the field value \(P(d)/Q(d)\) where the denominator is nonzero. Fix \(\gamma\ne1\) and let \(S\mid q\) be any regular place, meaning \(S\ne D,\gamma D\). A hit on a shortest word means that the trial is defined and
\[
              \frac{\gamma y}{y}\equiv\frac{P(d)}{Q(d)}
                            \pmod {S^{\,k+1}}.                         \tag{1}
\]
The congruence uses valuation at least \(k+1\) for the difference of the field values. Numerator and denominator may have a common factor. Take \(X\) larger than \(e,N(eI),(eW)^n\) and \((2e^{k+2}nHW)^n\), as well as the sampler threshold. Then \(q\) is prime to the fixed denominators, every \(w\) is a unit at all \(q\)-places, and \(d\) has valuation one at \(D\) and zero at all other places above \(q\).

## Counting the hits

With \(w,\gamma,P,Q\) fixed, define the polynomial over \(K\)
\[
 T(Z)=e^{k+2}\big((\gamma w)\,Z_1Q(Z)-w\,Z_\gamma P(Z)\big),
 \qquad s_k=\binom{n+k}{k}.
\]
Here \(1\) is the identity automorphism. The integer \(e^{k+2}\) clears denominators of every term of \(T(d)\). The nonzero coefficients of \(T(Z)\) have house at most \(2e^{k+2}nHW\) and are integral. At a regular place \(S\), (1) implies \(v_S(T(d))\ge k+1\), since \(d,\gamma d,w\) are units there and \(Q(d)\) is locally integral. Therefore \(q^{k+1}\mid N T(d)\). At every archimedean place one has
\[
     |T(d)|\le L H X^{(k+1)/n},\qquad
     L=2e^{k+2} n s_k C^{k+1}W .
\]
Thus \(T(d)=0\) or \(N T(d)/q^{k+1}\) is a positive integer at most \((LH)^n\). The CM norm is nonnegative. In both cases there is an integer \(j\in[0,(LH)^n]\) such that the lattice coordinates of \(d\) satisfy
\[
         N T(d)-j\left(\frac{N d}{NI}\right)^{k+1}=0 .                \tag{2}
\]
This is a polynomial over \(\mathbb Q\) of degree at most \(n(k+1)\). The norm of an element-valued polynomial here means the product of its conjugate polynomials, with the automorphisms also permuting the \(Z_\eta\).

Over \(\mathbb C\) the \(Z_\eta\) give independent linear coordinates on \(K\otimes_\mathbb Q\mathbb C\). Suppose \(T\) is nonzero and the polynomial in (2) is identically zero. Its first term is a product of conjugates of \(T\), and its second is a nonzero multiple of the monomial \((\prod_\eta Z_\eta)^{k+1}\). Unique factorization makes \(T\) itself one monomial. Every term of \(T\) contains \(Z_1\) or \(Z_\gamma\). At \(S\), both are units, its coefficient is a unit by the height cutoff, and just one of all the \(Z_\eta(d)\) has valuation one. Thus \(v_S(T(d))\le k\). These identically vanishing polynomial constraints produce no hits. For \(T\ne0\) and \(j=0\), the norm polynomial is nonzero.

Each remaining polynomial (2) has at most \(n(k+1)(3R_0X^{1/n})^{n-1}\) integer zeros in the indicated coordinate box. This is the elementary polynomial zero bound on a Cartesian grid, obtained by induction on the number of variables using the degree in the last variable. Each such generator contributes at most one rational prime, fixed by \(q=N d/NI\). There are at most \((2H+1)^{2n s_k}\) polynomial pairs in the entire menu. The actual sampler assigns each rational prime, conditional on acceptance, probability at most \(A\log(2X)/X\), where \(A\) does not depend on sufficiently large \(X\). Specifically, each rounded generator has mass at most a constant times the basis cell volume divided by the padded volume. There are at most \(n\) primes over a rational prime and at most \(w_K i_0\) log-box generators over each. Dividing by the core count in the narrow box yields \(A=O(n h_K/v_B)\), with effective polynomial \(\log A\) in the written data and precision. This step accounts for prime conditioning and finite rounding. [Individual-prime mass bound](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md#probability-for-the-narrow-sampler) · [Core count and rounding](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md#finite-precision-sampling-and-exact-acceptance)

Taking the union over all \(w,\gamma,P,Q,j\), the probability of a hit with \(T\ne0\), at **any** regular place, is at most
\[
 A n\,3^n (2H+1)^{2n s_k}\big(1+(LH)^n\big)\,
         n(k+1)(3R_0)^{n-1} X^{-1/n}\log(2X).                        \tag{3}
\]
For fixed \(k\), a lower cutoff with \(\log X\) polynomial in \(n\), the original bit size, \(\log(2H)\), the sampling precision and \(\log(1/\varepsilon)\) makes (3) at most \(\varepsilon\). No catalogue or source shell is enumerated in sampling. The same bound permits \(H\) to grow with \(X\). For example, \(H\le X^{1/[2n^2(2s_k+1)]}\) leaves a factor \(X^{-1/(2n)}\log(2X)\), up to constants independent of \(X,H\). A height defined by integral numerator and denominator is essential to this particular count.

## Exact exceptions and their readout

In the polynomial ring over \(K\), \(T=0\) precisely when
\[
 P(Z)=c\,Z_1 U(Z),\qquad Q(Z)=Z_\gamma U(Z),\qquad
                              c=\gamma w/w
\]
for a common nonzero polynomial \(U\). This follows by coprimality of the distinct variables \(Z_1,Z_\gamma\). At \(k=0\) the exceptional case is impossible. In particular every bounded-height menu at the **first** digit misses all the true ratios with the probability in (3). At \(k=1\), \(U\) must be constant. Even when the affine-linear formula is chosen after the prime and generator are known, a **second** digit hit therefore identifies an exact source relation except on the event in (3).

For a supplied finite bank of formulas, recognize this exceptional form by polynomial division and coefficient comparison. For each recovered \(c\), solve \(\gamma z=c z\) on the original field by rational linear algebra and intersect with \(I\) by integer normal form. Its nonzero solutions form one line over \(\operatorname{Fix}(\gamma)\), since the ratio of any two is fixed by \(\gamma\). For \(\gamma(\zeta)=\zeta^5\) the fixed field is \(\mathbb Q(i)\), so the induced source lattice has ordinary rank two. Exact planar SVP and comparison in the original Gram cost polynomial bit time per formula, including false trials. An exceptional formula attached to a winner produces a true original minimum. A formula yielding no winning line carries no certificate of global optimality.

## A first digit for prime-dependent formulas

There is a stronger conclusion at every precision, including the first digit. The only extra variable needed for the exception is the index \(\eta\) with \(S=\eta D\). Remove common powers of \(Z_\eta\) from \(P,Q\). Except on the event bounded below, a hit requires their specializations at \(Z_\eta=0\) to be nonzero and to satisfy
\[
          \left.\frac{P}{Q}\right|_{Z_\eta=0}
                        =\frac{\gamma w}{w}\frac{Z_1}{Z_\gamma}
                 \quad\text{as a rational function}.                  \tag{4}
\]
Thus a given finite list costs at most \(n\) symbolic specialization trials per formula. The resulting source scalars give the same original Gaussian-line solver. A bounded-height coefficient menu with \(k=0\) cannot satisfy (4).

To prove (4), use each of \(P,Q,T\) that is a nonzero polynomial. Divide out **all** its coordinate powers, leaving \(J(Z)\) divisible by none of the \(Z_\xi\). Write \(d(\mathbf t)=\sum_j t_j\beta_j\) in the written ideal basis. The integer polynomials
\[
   F(\mathbf t)=N(e\,d(\mathbf t)),\qquad
   G_J(\mathbf t)=N\big(e^{k+1}J((\xi d(\mathbf t))_{\xi\in G})\big)
\]
have no common complex factor. Indeed the embedding coordinates are independent. The factors of \(F\) are just these linear coordinates and no conjugate of \(J\) has such a factor. Clearing by \(e^{k+1}\) makes every coefficient integral before taking the norm. We bound the number of sampled \(d\) for which \(J(d)\) vanishes at **any** place above \(q\). Such a \(q\) divides both integer evaluations.

Here are explicit height bounds for this count. Set \(s=k+1,\ u=n(s+1),\ D_*=uns\), and \(V=\max(1,\max_j\operatorname{house}(\beta_j))\). Both integer polynomials have coefficient one-norm at most
\[
       H_*=\left[\max\big(2,\,4s_k e^{k+2}nHW (neV)^s\big)\right]^n .
\]
Each embedding basis linear form has coefficient one-norm at most \(nV\). Substitution, multiplication and the product over embeddings give the displayed bound also for a monomial-stripped \(T\). The resultant in the last coordinate, \(\mathcal R=\operatorname{Res}_{t_n}(F,G_J)\), is a nonzero polynomial in the first \(n-1\) coordinates. A nonzero constant \(G_J\) is allowed. Its Sylvester determinant uses at most \(u\) rows, whence \(\deg\mathcal R\le D_*\) and \(\|\mathcal R\|_1\le u!H_*^u\). The leading coefficient of \(F\) in \(t_n\) is the fixed nonzero integer \(N(e\beta_n)\). Increase \(X\) beyond its magnitude and require \(2 R_0 X^{1/n}<X\).

For a prefix where \(\mathcal R\ne0\), every candidate \(q\in[X,2X]\) divides its nonzero integer value. There are at most
\[
       V_*=\frac{D_*}{n}
                +\frac{\log(u!H_*^u)+D_*\log R_0}{\log X}
\]
such primes. For each, \(F\) has at most \(n\) roots in \(t_n\bmod q\), and the coordinate interval contains at most one representative per root. A zero prefix of \(\mathcal R\) admits the full last-coordinate interval. The Cartesian grid bound for that prefix still gives a total of at most \(D_*(3R_0X^{1/n})^{n-1}\) generators. Combining both cases, applying the actual conditional prime mass bound and taking the union as before bounds the exceptional probability by
\[
       3 A n\,3^n(2H+1)^{2n s_k}
                (D_*+nV_*)(3R_0)^{n-1}X^{-1/n}\log(2X).             \tag{5}
\]
The factor three pays the three stripped polynomials. For fixed \(k\), a polynomial lower cutoff on \(\log X\) in the same data as (3) makes (5) arbitrarily small. The sieve is a counting argument. Its resultants and exponentially many candidate formulas need not be generated.

Outside (5), every nonzero tested polynomial \(A'(Z)\in\{P,Q,T\}\) has
\[
                 v_{\eta D}(A'(d))=\operatorname{ord}_{Z_\eta} A'
\]
simultaneously for every \(\eta\), because its stripped factor is a unit there and exactly one conjugate of \(d\) has order one. If \(T\) is identically zero, the exact exception already applies. Otherwise, a unit-valued ratio hit at precision \(a\ge1\) forces equal coordinate orders \(p=\operatorname{ord}_{Z_\eta}P=\operatorname{ord}_{Z_\eta}Q\) and \(\operatorname{ord}_{Z_\eta}T\ge p+a\). Here \(Z_1(d),Z_\gamma(d),w\) and the clearing integer are units at this regular place. Dividing by \(Z_\eta^p\) and specializing gives (4). In fact the resulting cross product vanishes modulo \(Z_\eta^a\) as a formal polynomial. Conversely those symbolic conditions imply the local congruence whenever the specialized denominator after division has unit value. At \(a=k+1\) a nonzero \(T\) cannot satisfy the order condition since every monomial has degree at most \(k+1\) and contains \(Z_1\) or \(Z_\gamma\).

## A product or a line on the two neighbors of the pole

Let \(\gamma(\zeta)=\zeta^5\) have order \(h=n/2\), \(E=\mathbb Q(i)\), and write
\[
 p=(qy)(D),\qquad r_\pm=(\gamma^{\pm1}y)(D)/p,\qquad
 U(Z)=\prod_{\nu\ne1}Z_\nu,\quad Z_\pm=Z_{\gamma^{\pm1}} .
\]
These are the two neighboring readings in opposite index order to \(y(\gamma^{\pm1}D)\). All three residues are units. In fact \(q/d=U(d)/NI\) gives
\[
       r_+r_-=\frac{(NI)^2}{Z_+Z_-U^2}\,
                       \frac{(\gamma w)(\gamma^{-1}w)}{w^2}
                  \pmod D .                                            \tag{6}
\]
For a proposed product \(P(d)/Q(d)\), remove the common \(Z_1\)-order from \(P,Q\) and set \(Z_1=0\). Except on a set of probability tending to zero with the same \(X^{-1/n}\log(2X)\) bound, a hit on a winner forces both specializations to be nonzero and
\[
           c=\left.\frac{P\, Z_+ Z_- U^2}{Q (NI)^2}\right|_{Z_1=0}
                 =\frac{(\gamma w)(\gamma^{-1}w)}{w^2}                 \tag{7}
\]
as a **constant field element**. Apply the resultant argument to \(P,Q\) and to \(P Z_+Z_-U^2 w^2-Q(NI)^2(\gamma w)(\gamma^{-1}w)\). For the latter clear by \(e^2\operatorname{den}(NI)^2\). Removing monomial factors leaves at most \(2s_k\) terms, of degree at most \(s=k+2n\) and coefficient house at most \(2e^2(\operatorname{num}(NI)+\operatorname{den}(NI))^2 nHW^2\). In the proof of (5) use these bounds before substituting \(d(\mathbf t)\) and clearing that substitution by \(e^s\). The number of trial formulas is still \((2H+1)^{2n s_k}\), since \(Z_+Z_-U^2\) is one public monomial. The resulting cutoff on \(\log X\) is polynomial at fixed \(k\).

One exact product \(c\) gives at most four original Gaussian lines. Indeed \(v=\gamma w/w\) satisfies \(v/(\gamma^{-1}v)=c\), hence \(\gamma v=(\gamma c)v\). Solve the latter linear equation, returning an empty result or \(v_0E\). Write \(v=t v_0\). Its norm to \(E\) must be one, so \(t^h=1/N_{K/E}v_0\). Compute all Gaussian rational solutions by repeated exact square roots. For \(a+bi\), first check that \(a^2+b^2\) has rational positive square root \(s\), then use rational square tests on \((s+a)/2,(s-a)/2\) and verify the signs. There are at most four roots at each stage because the roots of unity in \(E\) have order dividing four. For each \(t\) solve \(\gamma z=t v_0 z\) and minimize on \(I\) intersected with that Gaussian line. Each specified formula has deterministic polynomial bit cost for testing constancy in (7), solving the linear equations and pricing all candidates.

For a projective line \(A(d)r_++B(d)r_-=C(d)\) with three polynomial coefficients, assume \(h>2\). Remove their minimum common \(Z_1\)-order so the specialized row stays nonzero. The same argument equates the coefficients after setting \(Z_1=0\) in
\[
        (NI)A Z_-\,\gamma w + (NI)B Z_+\,\gamma^{-1}w
                              - C U Z_+Z_-\,w=0 .
\]
At least one resulting coefficient row is nonzero on the three formal slots. Apply \(\gamma\) to that row to get a nonzero consecutive skew equation of order at most two in the original \(w\). Its kernel has \(E\)-dimension at most two by the Moore determinant criterion, so one exact SVP in ordinary dimension at most four completes each trial. The same height calculation uses at most \(3s_k\) terms and at most \((2H+1)^{3n s_k}\) proposed rows. When \(h=2\) the two neighbors coincide and the two equal slots must first be combined. An identity between them supplies no constraint. For a fixed bank the work is polynomial per written formula. No enumeration of all bounded coefficient arrays is needed or implied.

Earlier probability bounds excluded particular short physical readings or small rational lane-grade ratios. Here the prime generator itself enters the candidate formula. The two norm forms in (5) account for that dependence. The estimate applies to sources with large normalized minimum and allows every root rotation of every original winner. Acquiring a winning unrestricted residue from the full prime data remains open. [Physical coefficient windows](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md) · [Rational lane-grade height](TERNARY_HERMITIAN_HYPERPLANE_WITH_NONCONSTANT_LANE_PROFILES.md)

## A bounded second difference that recovers the entire first shell

For \(z\ne0\) put \(v(z)=\gamma z/z\) and \(c(z)=(\gamma z)(\gamma^{-1}z)/z^2\). Let \(q_0(b)=\operatorname{Tr}(b\bar b)/n\), the sum of squares of the power-basis coefficients. For a fixed integer \(C_0\), try \(c=A/B\) for all nonzero \(A,B\in R\) of \(q_0\)-grade at most \(C_0\). Each has at most \(C_0\) occupied positions and each coefficient has magnitude at most \(\sqrt{C_0}\). The cost is \(n^{O(C_0)}\operatorname{poly}(\text{input bits})\), including every failed Gaussian-line calculation in (7). A known nonzero field factor may multiply every trial. A hit on any first word recovers an original optimizer. On a prime compiled from this chart, multiplying a trial by the public factor \((NI)^2/(Z_+ Z_- U^2)\) in (6) gives the actual neighboring product modulo \(D\). The source-line solver needs only its exact trial \(c\).

The following family works for every dyadic \(n\ge8\). Let \(h=n/2\), \(\tau=\gamma^{h/2}\), \(\beta=2-\zeta\), and use cyclic indices modulo \(h\). Set
\[
   e_j=\min(j,h-j)\quad(0\le j<h),\qquad
   b_j=\gamma^j\beta,\qquad w=\prod_{j=0}^{h-1} b_j^{e_j}.
\]
The order-two element of \(\langle5\rangle\bmod 2n\) is \(1+n\), so \(\tau\zeta=-\zeta\). Every conjugate of \(\beta\) has norm \(2^n+1\). The \(n\) conjugate principal ideals are pairwise coprime: none meets the dyadic place, and modulo an odd prime the image of \(\zeta\) has exact order \(2n\), since \(\zeta^n=-1\). Equality of two distinct conjugates of \(\zeta\) in that residue field is therefore impossible. This uses no factorization or primality assumption on \(2^n+1\). The sum of the \(e_j\) is \(h^2/4\), and every \(b_j\) has house at most three. Thus \(w\) has \(O(n^2)\) bits per power-basis coefficient, and \(Nw\) has \(O(n^3)\) bits. Inversions, changes of gauge and ideal bases below all have polynomial written size.

In \(v(w)\), the exponent of \(b_j\) is \(e_{j-1}-e_j\). It is \(-1\) for \(1\le j\le h/2\) and \(+1\) elsewhere. Its integral denominator ideal \(\{b\in R:bv(w)\in R\}\) consequently has norm \((2^n+1)^{h/2}\). Every representation \(v(w)=A/B\) with integral \(A,B\ne0\) satisfies
\[
           q_0(B)\ \ge\ |N B|^{2/n}\ \ge\ (2^n+1)^{h/n}
                        =\sqrt{2^n+1}.
\]
The exponents of \(c(w)\) are instead \(e_{j-1}+e_{j+1}-2e_j\), equal to \(2\) at zero, \(-2\) at \(h/2\), and zero elsewhere. Thus \(c(w)=(2-\zeta)^2/(2+\zeta)^2\), with both entries of grade \(33\). For every root of unity \(\epsilon\), the two changes \(v(\epsilon w)/v(w)\) and \(c(\epsilon w)/c(w)\) are roots of unity. Their action preserves denominator ideals and integral coefficient grades.

To specify the original metric, take any public positive rational marked weight \(\alpha_*\in K^+\) for which \((R,q_{\alpha_*})\) has exactly the signed powers of \(\zeta\) as first shell. One may take the coefficient cube in every degree. The verified Fourier construction applied to cubes also supplies a growing sequence with normalized minimum \(n^{1-o(1)}\), a public \(g\in K^\times\) of polynomial written height with \(\alpha_*=g\bar g\), and exactly this full root shell. In that construction all mixed packets are strictly more expensive, every pure packet preserves its lower grade, and every rotated power occurs. Its deterministic mask construction applies along the degree sequence in its search reduction. [Fourier amplification and multiplier heights](FOURIER_AMPLIFICATION.md)

Take \(I=wR\) and \(\alpha=\alpha_* /(w\bar w)\). The isometry \(a\mapsto wa\) shows that the original first words are exactly the \(2n\) elements \(\epsilon w\), with the model's normalized minimum. The grade-\(33\) second-difference bank reaches all their Gaussian lines. On any candidate word \(z\), one can check \(I=zR\) by integer normal form and check \(\alpha z\bar z/\alpha_*\in\mathbb Q_{>0}\) exactly. These two tests certify that precisely the \(2n\) rotations of \(z\) are the whole original shell. Every member of the family passes. If first-ratio guesses instead have integral denominators of grade below \(\sqrt{2^n+1}\), they miss every rotation in this written chart. For any fixed finite such bank the same exclusion holds for the compensated first ratio at all sufficiently tall primes: each failed equality has a nonzero cleared norm, and one can take \(q\) larger than all these norms and the denominators. A known model could also be recognized by a direct isometry test.

One can keep the *same* input weight \(\alpha_*\) and make the moving ideal unitary. Put \(u=w/\bar w\) and take \(I=uR\), so \(I\bar I=R\) and \(|\sigma u|=1\) everywhere. Its original shell is \(\{\epsilon u\}\). The supports of the ideals \((b_j)\) and \((\bar b_j)\) are disjoint, since complex conjugation is outside \(\langle\gamma\rangle\). The denominator of \(v(u)\) now has norm \((2^n+1)^h\), and every integral clearing element has grade at least \(2^n+1\). Yet \(c(u)=A/\bar A\) has
\[
    A=\big[(2-\zeta)(2+\zeta^{-1})\big]^2
      =1+12(\zeta^{-1}-\zeta)+4(\zeta^{-2}+\zeta^2),
      \qquad q_0(A)=321 .
\]
The five signed positions are distinct at every stated degree. The grade-\(321\) bank and the same model test therefore recover all ties. If \(\alpha_*=g\bar g\), the ordinary coefficient metric on the fractional ideal \(g uR\) gives an isometric canonical presentation. Multiply its second-difference trials by the public \(c(g)\). For comparing the two menus in this presentation, divide first-ratio trials by the corresponding public \(v(g)\); the same denominator lower bound then applies. Clearing the ideal by a rational integer changes the squared grades by a common factor and leaves both ratios intact. These are separations for the two specified menus in known gauges, including at growing normalized minimum. The first difference itself has polynomial binary description in this construction, so the result imposes no restriction on which numbers an unrestricted source-informed selector can name.
