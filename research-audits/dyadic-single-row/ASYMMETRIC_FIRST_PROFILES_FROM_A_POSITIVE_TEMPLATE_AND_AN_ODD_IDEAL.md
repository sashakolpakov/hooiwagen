# Recovering an asymmetric first profile from a positive template

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), \(R=O_K\), and let \((I,\alpha)\) be a unary marked lattice with integral bilinear Gram and squared form \(q(x)=\operatorname{av}_K(\alpha x\bar x)\). Put \(H=(\alpha)I\bar I\subseteq R\). This ideal and the Hermitian value \(h=\alpha x\bar x\) are unchanged by scalar recharting. A bare marked Gram supplies a fractional ideal chart and its metric by rational linear algebra. Let \(E=\mathbb Q(\zeta_{2n}^{m})\) be a proper standard CM subfield of degree \(b=n/m\ge2\), write \(F_0=E^+\), and let \(\pi=1-\zeta_{2n}\). For positive Hermitian values, \(\operatorname{av}_{K/E}\) denotes the field trace divided by \(m\).

## A condition on an unknown first

Take a written totally positive \(w\in K^+\), put \(c=\operatorname{av}_{K/E}w\), and verify
\[
              2w>c\ \text{at every embedding},\qquad
              v_\pi(H/(w))\equiv0\pmod{2m}.
\]
If \(x\) is an original first and the ideal of \(h/w\) extends from \(F_0\) away from two, then **\(h/w\in F_0\) for this very word**. In particular the full Hermitian value can be asymmetric. For a canonical unimodular source \(H=R\), the second test just concerns the dyadic valuation of the template. The constant template recovers the [individual first-value descent](LOWER_HERMITIAN_VALUES_FROM_THE_ODD_IDEAL_OF_AN_UNKNOWN_FIRST.md). The half-floor criterion for pure packets on a product has also been used to recover [hidden lower packets](RECOVERING_HIDDEN_LOWER_PACKETS_FROM_A_POSITIVE_GENERATOR_AND_ORDINARY_SUMMANDS.md).

To prove the statement let \(s\in[0,m-1]\) be the residue of \(v_\pi(h/w)/2\) modulo \(m\). This valuation is even since \(h/w\in K^+\). The ideal of \((h/w)/(\pi\bar\pi)^s\) extends from \(F_0\) at every place; the dyadic ramification index from \(F_0\) is \(2m\). The extended ideal has a totally positive generator. Contract to \(K^+\) and take the relative norm to \(F_0\); the \(m\)-th power of the contracted lower ideal is narrowly principal. The odd narrow class number in \(F_0\) and the square property of totally positive units in \(K^+\) give
\[
                  h=w(\pi\bar\pi)^s d u^2,\qquad
                  d\in(F_0)_{>0},\quad u\in O_{K^+}^{\times}.
\]
Here \(d\) is totally positive, and all uses of this representation are existential. [Class and unit descent](ONE_SHORT_PROJECTED_WINDOW_AND_SPARSE_REPAIRS_AT_ODD_PACKET_DEFECTS.md#exact-extensions-on-a-unimodular-input)

For the integral cofactor \(A=(x)I^{-1}\) we have \((h)=H A\bar A\). The dyadic congruence gives \(v_\pi(A)\equiv s\bmod m\), hence \(v_\pi(A)\ge s\). Thus \(z x/(\pi^s u)\in I\) for every \(z\in R\). Its original squared cost is exactly
\[
              \operatorname{av}_K(d w\,z\bar z).
\]
The word \(z=\pi^s u\) is a shortest nonzero word on **all** \(R\) in this metric. Expand \(z=\sum_{j<m}\zeta_{2n}^j z_j\) with \(z_j\in O_E\). In weight \(dc\) the squared norm is the sum of the lower packet costs. A pure packet has the same cost in weights \(dw\) and \(dc\), by the relative trace. A word with at least two occupied packets in weight \(dw\) costs strictly more than half its \(dc\)-cost, which is at least twice the lower minimum before halving. Every minimizer is therefore pure. Its dyadic valuation is a multiple of \(m\), forcing \(s=0\). Writing \(u=\zeta_{2n}^j z_j\) gives \(h/w=d z_j\bar z_j\in F_0\).

## Enumerating lower symbols and checking the original word

For a matching template the parameter to enumerate is
\[
                    l=\operatorname{av}_{K/E}h=c\,h/w .
\]
This is in \(O_E^+\): on the relative integral basis \(1,\zeta_{2n},\dots,\zeta_{2n}^{m-1}\) the normalized trace extracts the constant coefficient. It is totally positive and \(\operatorname{av}_E l=q(x)\). For any known integer cap \(B\ge\mu(I)\), enumerate the real power-basis coordinates of \(l\) in \([-B,B]\); the coefficient of each root power is a normalized trace bounded by \(\operatorname{av}_E l\). There are at most \((2B+1)^{b/2}\) candidates. This numerical count is independent of the height, denominators and smallest embedding of \(w\). For each candidate form \(v=(w/c)l\) **exactly**, test integrality, positivity and cap, and form the fractional ideal \(C=(v)H^{-1}\). Reject a nonintegral \(C\). The input ideal \(H\), the field elements and the template checks may all be computed in the root chart.

At a conjugation-fixed prime require \(v_P(C)\) even. For the other primes, the number of integral \(A\) satisfying \(A\bar A=C\) is
\[
                         D(C)=\prod_{\{P,\bar P\},\ P\ne\bar P}(v_P(C)+1),
\]
since \(C=\bar C\). Skip a failed parity test or a count above a written budget \(T\). Try every retained allocation with the [prescribed-norm generator algorithm](https://doi.org/10.1137/17M115390X) on \(IA\) with target \(v/\alpha\), and verify the returned words in the original lattice and metric. A matching first with \(D(C)\le T\) is found up to a root of unity. False profiles and equal-cost alternatives are included in these cost bounds. The smallest returned nonzero candidate is an original first under the stated coverage condition. To recover all ties require coverage for all their profiles and include every signed rotation.

For an input-acquired menu of \(M\) field/template pairs, multiply the bounds by \(M\), including the work to construct and test the full menu. If \(b\le b_*\), the cost after acquisition is at most
\[
       M(2B+1)^{b_*/2}(T+1)\operatorname{poly}(n,\beta_*,\log(2+B)).
\]
Here \(\beta_*\) bounds the written root data and maximum per-template height. With general binary input the stated bound uses verified quantum integer factoring and Las Vegas finite-field factorization; norms of numerator and denominator ideals of each \(C\) have polynomial **bit length**. Classical Las Vegas arithmetic suffices if the relevant rational norm factors are supplied. With verified prime-ideal decompositions of \(C\), the remaining tests and generation are deterministic. There is another deterministic option for \(B=\operatorname{poly}(n)\), \(b_*=O(\log n)\): supply the prime-ideal decomposition of \((w/c)R\,H^{-1}\) once per template, then factor \(N_{F_0/\mathbb Q}l\le B^{b/2}\) by trial division and factor the upper cyclotomic polynomial at its primes in polynomial **numerical** prime time. This can add a factor \(B^{O(b_*)}\). In particular binary height of a template by itself does not authorize trial division on its norm. When \(M,T\le2^{O(\log^2(2n))}\), \(B=\operatorname{poly}(n)\), \(b_*=O(\log n)\), and menu acquisition and per-template heights have strict quasipolynomial cost times a fixed polynomial in root bit length, the full algorithm has this same form. On canonical unimodular input one may take \(B=n\). A missing matching template or an excessive allocation count can leave the search inconclusive.

## A weighted family with no proper standard symmetry at any first

Take dyadic \(b\asymp\log(2n)\) and \(E=K_b\). In the lower field start at the ring of fixed degree and form the [binomial tower](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md#the-physical-cycle), multiplying by \(3+\zeta_{2j}\) at every doubled degree \(j\) after extension. Call the resulting integral principal ideal \(J\). The strict pure-packet test holds since \(D_0=4>|3|\) at each double. Two occupied blocks with two nonzero differences already give a strict excess through the \(D_0\)-term; the one-difference branch costs at least \(11\mu_{\rm lower}\) against \(10\mu_{\rm lower}\). Thus every first of \(J\) is a signed rotation of the product generator. Its squared minimum in coefficient units grows by 10 per step, and its determinant-normalized squared minimum is \(\Theta(b^{\log_2(10/9)})\) at fixed base degree.

For an unreported even integer \(4\le a\le n\) take the upper input ideal \(I=(a+\zeta_{2n}) J R\) with coefficient metric. A field chart can instead be entirely hidden by marked isometry. The source is integral and generally nonunimodular. Try the positive templates
\[
             w_a=(a+\zeta_{2n})(a+\zeta_{2n}^{-1})
                 =a^2+1+a(\zeta_{2n}+\zeta_{2n}^{-1}).
\]
They use only the written mark and the numerical trial. For example, select only trials for which \(H/(w_a)\) is exactly extended from \(F_0\), by contraction and extension of ideals; the true \(a,b\) pass. The dyadic choices of \(b\) in the stated range can also be tested. The relative mean is \(a^2+1\) and every embedding exceeds half this mean, since \(2(a-1)^2>a^2+1\). In the model the pure-packet argument on \(J R\) now gives every original first as \((a+\zeta_{2n})\zeta_{2n}^j z\) for a lower first \(z\). Each generates \(I\). Its value \(h=w_a z\bar z\) gives \(C=R\), so there is exactly one allocation on the true branch. A fixed polynomial cap follows from \((a^2+1)\mu(J)\) with \(\mu(J)\le b^{\log_2 10}\). The determinant normalization adds the upper ratio \((a^2+1)/(a^n+1)^{2/n}\), bounded above and below by absolute positive constants, so the normalized minimum still grows with \(b\).

The top involution \(\zeta_{2n}\mapsto-\zeta_{2n}\) fixes \(z\bar z\). The odd supports of \(w_a\) and its involute are disjoint: a common prime would divide \(2a(\zeta_{2n}+\zeta_{2n}^{-1})\), whose second factor apart from \(a\) has only dyadic divisors, and \(w_a\equiv1\bmod a\). The template is a dyadic unit, and all its conjugates are greater than one, so its odd support is nonempty. Consequently no original first has even its **odd value ideal** extended from any proper standard subfield. The exact readout above still applies from a bare marked Gram. This family has a separate binomial structure; it establishes that the template condition can hold in the absence of the untwisted symmetry.

On canonical unimodular inputs there is a counting limitation for lists fixed independently of the source class. Each template with \(b=O(\log n)\) supplies only \(2^{O(\log^2 n)}\) possible values through grade \(n\). Each realizable integral value accounts for at most \(\exp(O(n))\) relative ideal classes by the [integral divisor and class bounds](../../IDEAL_CLASS_MINIMUM.md#consequences-for-the-search). The relative class population has size at least \(n^{n/4}\exp(-O(n))\). Even a fixed strict quasipolynomial list of templates therefore covers a fraction at most \(n^{-n/4}\exp(O(n))\). This count does not apply to arbitrary input-dependent lists whose union over the classes is larger.
