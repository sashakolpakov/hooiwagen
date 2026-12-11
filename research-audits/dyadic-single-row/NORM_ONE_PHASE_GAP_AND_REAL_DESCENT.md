# A norm-one phase gap and exact unary balls below twice the determinant scale

Alexander Kolpakov

Every nonroot norm-one element of a dyadic cyclotomic field has denominator norm at least \(5^{n/8}\). This gives a complete phase list beyond \(\sqrt2\) around a sufficiently close acquired phase. Together with real-circle descent and scalar-value recovery, it prices the whole unary ball through \(Cg\), for every fixed \(C<2\), on an input-recognizable class. The class includes all principal ideals without a supplied principal generator, and all conjugation-stable ideals, including nonprincipal ones. The argument does not extend the phase-list radius at an arbitrary center.

## The universal norm-one gap

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), with \(n\ge2\) a power of two. For \(\theta\in K^\times\) put
\[
 \mathfrak d(\theta)=\{a\in R:a\theta\in R\},\qquad
 D(\theta)=N_K\mathfrak d(\theta).
\]
If \(\theta\bar\theta=1\), its valuation at the unique dyadic prime is zero. Its denominator norm is therefore odd. The positive and negative divisor parts have equal norms, so
\[
 H_R(\theta)=\sum_{\mathfrak P}|v_{\mathfrak P}(\theta)|\log N\mathfrak P
                         =2\log D(\theta). \tag{1}
\]
**Gap theorem.** Every norm-one nonroot satisfies
\[
 D(\theta)\ge5^{n/8},\qquad \exp(H_R(\theta)/n)\ge5^{1/4}. \tag{2}
\]

Split into even and odd coefficient halves. If only one half is occupied, remove its root factor and descend. For an element of the lower field its denominator ideal upstairs is extended from downstairs, by \(\max(0,-ev)=e\max(0,-v)\). Thus the normalized denominator, oddness and norm-one identity are preserved. A descent reaching \(\mathbb Q\) gives a root. For a nonroot there is a first mixed degree \(d\).

At that degree write \(\theta=u+\zeta_{2d}v\) over \(E=\mathbb Q(\zeta_{2d}^2)\), with \(u,v\ne0\). Applying the two relative embeddings to \(\theta\bar\theta=1\) gives \(u\bar u+v\bar v=1\). Set \(A=u\bar u\). Every embedding has \(0<A<1\). The coefficients \(u,v\) are integral at two, since \(O_{K_d}=O_E\oplus\zeta_{2d}O_E\), also after completion. Thus \(A\ne1/2\).

Let \(D_d\) be the denominator norm in degree \(d\), and \(\mathfrak c=\mathfrak d(\theta)\cap O_E\). The injection \(O_E/\mathfrak c\hookrightarrow O_{K_d}/\mathfrak d(\theta)\) gives \(N_E\mathfrak c\le D_d\). The ideal \(\mathfrak c\) clears both \(u,v\); hence \(\mathfrak b=\mathfrak c\bar{\mathfrak c}\) clears \(A,1-A,1-2A\). For
\[
                   P(A)=A^2(1-A)^2(1-2A)
\]
the ideal \(P(A)\mathfrak b^5\) is integral and nonzero. Consequently
\[
                   |N_E P(A)|\ge(N_E\mathfrak c)^{-10}\ge D_d^{-10}.
\]
On \([0,1]\), put \(t=|1-2a|\). Then
\[
 |P(a)|=t(1-t^2)^2/16\le1/(25\sqrt5)=5^{-5/2},
\]
with maximum at \(t^2=1/5\). There are \(d/2\) embeddings of \(E\), so \(D_d^{-10}\le5^{-5d/4}\), giving \(D_d\ge5^{d/8}\). The preserved normalized denominator proves (2) in the original degree.

This improves the earlier odd-denominator estimate specifically under the exact norm-one identity. Optimality of the constant is not asserted. [Earlier denominator theorem](../../SMALL_DENOMINATOR_SVP.md#proof-by-splitting-coefficients)

A separate degree-160 polynomial certificate strengthens the gap to \(\exp(H_R(\theta)/n)>153/100\), enlarging the recognized center radius to \(1039/1000\). The elementary constant (2) suffices for every claim in this note. [Stronger gap and a nonprincipal example](NEARBY_NORM_ONE_GENERATORS_AND_THE_RADIUS_TWO.md#an-explicit-separation-constant-above-153)

## An acquired center gives the complete larger phase list

For a supplied fractional ideal \(U\), write
\[
 H_U(\theta)=\sum_{\mathfrak P}|v_{\mathfrak P}(\theta)-v_{\mathfrak P}(U)|\log N\mathfrak P.
\]
Suppose a norm-one phase \(\theta_0\) has been acquired with \(H_U(\theta_0)\le n\log\delta\). If \(T\delta<5^{1/4}\), every norm-one \(\theta\) through radius \(T\) satisfies
\[
 H_R(\theta/\theta_0)\le H_U(\theta)+H_U(\theta_0)
                       <n\log(5^{1/4}). \tag{3}
\]
Thus \(\theta/\theta_0\) is a root by (2). Test the \(2n\) root multiples of \(\theta_0\) to get the complete list. They have identical finite divisors, so identical distances from \(U\). The inequality in (3) is strict.

There are two priced input-only recognition tests.

* The prescribed-generator algorithm tests whether \(U\) has a generator \(\theta_0\) with \(\theta_0\bar\theta_0=1\), and supplies it on success. Then \(\delta=1\). No principal generator is assumed as advice. [Prescribed-generator reconstruction](../../CORRELATION_ROUTE.md)
* For any fixed rational \(1<\delta<\sqrt2\), run the complete dyadic phase list through \(\delta\). A nonempty list supplies \(\theta_0\). An empty list makes this recognition test decline; it does not certify emptiness at radius \(T\). [Phase-list algorithm and failed-work cost](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

For the physical consequence fix
\[
                    T=37/25,\qquad \delta=101/100. \tag{4}
\]
Their product is \(3737/2500<299/200\), and \((299/200)^4<5\). Thus the second test recognizes the condition that some phase lies within radius \(101/100\), with zero-error expected quantum quasipolynomial cost. The first test is a simpler sufficient condition.

## Complete physical balls on the recognized class

Let \(I\) be a fractional ideal with positive trace metric \(q(w)=\operatorname{av}_K(\alpha w\bar w)\), let \(g=\operatorname{covol}(I)^{2/n}\) in that metric, and put \(U=I/\bar I\). For every fixed rational \(1<C<2\), on each input passing either recognition test, the complete nonzero ball through any \(B\le Cg\) is listable in bounded-error quantum time
\[
                  2^{O_C(\log^2(2n))}\operatorname{poly}(\beta).
\]
This returns a shortest word whenever \(\mu(I)\le Cg\); the complete-list guarantee also covers an empty queried ball. Recognition and failed branches are charged. Degree two uses Gaussian arithmetic. Smaller fixed caps are covered by choosing a larger fixed \(C\) in this interval.

For a sought word put \(b=\alpha w\bar w\), \(t=\operatorname{GM}(b)/g\), \(A_w=(w)I^{-1}\), and \(\theta=w/\bar w\). Then
\[
 t=(N_KA_w)^{2/n},\qquad H_U(\theta)\le2\log N_KA_w=n\log t.
\]
If \(t\le T\), (3) lists its phase. Solve \(x=\theta\bar x\), intersect the resulting real line with \(I\), and use the original metric. Its normalized real determinant scale \(g^*\) is at least \(g\). The real binary-circle descent lists all its words through \(Cg\) at every fixed \(C<2\).

If \(t>T\), run the strengthened Laguerre scalar search with parameter \(u=1\). Its strict asymptotic sufficient condition is
\[
                              C^2<\mathrm e T. \tag{5}
\]
This holds even at \(C=2\): \(\mathrm e>65/24\) by its positive series, and \((65/24)(37/25)=2405/600>4\). A fixed degree in the finite determinant test therefore suffices. Every positive scalar candidate in the original value ideal through \(B\) has normalized cofactor at most \(B/g\le C<2\). The named-value decoder prices all completions, including rejection of unrealizable candidates. Physical basis refresh bounds false-branch heights. The strict cap \(C<2\) is still needed in real descent and prescribed-value completion; (5) alone does not extend the endpoint. [Real-circle and scalar branches](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md) · [Named-value completion](../../DYADIC_NORM_COMPLETION.md)

Every principal \(I=(a)\) passes the first recognition test, since \(I/\bar I=(a/\bar a)\) has a norm-one generator. The input need not supply \(a\). Every conjugation-stable ideal passes with \(U=R\), even if it is nonprincipal. Other ideals can pass either test. The guarantee is conditional on the test outcome and the fixed ratio cap; it does not assert that every input passes.

## Why scalar transport does not guarantee a nearby center

Known norm-one principal transport and Galois conjugacy preserve the complete distance problem:
\[
 H_{(\gamma)U}(\gamma\theta)=H_U(\theta)\quad(\gamma\bar\gamma=1),
 \qquad H_{\sigma U}(\sigma\theta)=H_U(\theta). \tag{6}
\]
Both maps biject the norm-one phases. In particular a scalar rechart \(I\mapsto aI\), with metric transported by \((a\bar a)^{-1}\), replaces \(U\) by \((a/\bar a)U\). It cannot turn an empty \(\delta\)-ball into a nonempty one. Conjugating the entire input has the same limitation.

The overlap rule (3) is complete once a sufficiently close phase has been acquired. It supplies no general existence guarantee. A nonprincipal transport or another operation using the global arithmetic and physical metric would need a separate coverage and cost argument. Such operations, and phase listing beyond \(\sqrt2\) at arbitrary centers, remain open here.

The denominator argument and physical consequence were checked independently by two collaborating agents and the primary researcher. No numerical experiment or rerun was used. This note is separate from the published manuscript and release files.
