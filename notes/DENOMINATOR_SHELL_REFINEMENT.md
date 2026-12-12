# A larger exact shortest-shell range for dyadic inverse ideals

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), and give its field of fractions the squared coefficient norm \(q(x)=\operatorname{Tr}(x\bar x)/n\). Let \(D\) be an integral ideal with absolute norm \(H\).

**Theorem.** If \(H<(123/100)^n\), the squared minimum of \(D^{-1}\) is one. When \(n\ge4\), its entire shortest shell has \(2n\) vectors unless \((1-\zeta_8)R\mid D\), in which case there are \(6n\). When \(n=2\), there are \(2n\). The \(2n\) vectors are the signed coefficient units. The \(4n\) possible additional vectors have four coefficients \(\pm1/2\) in exactly one quartic block. In particular every odd-index inverse ideal in this range has precisely the root shell.

The earlier proof gives the sharp threshold \(2^{n/4}\) for the *first extra vectors* at arbitrary index and proves the full classification through \(((2+\sqrt5)/2)^{n/4}\). This theorem extends the latter range using a univariate rational certificate. For a split-prime Jacobi lattice with \(s\) arbitrary checks removed, the same proof preserves its squared minimum \(p\) and its \(2n\) minimizers whenever \(p^s<1.23^n\). [Earlier bounds and the sharp example](SMALL_DENOMINATOR_SVP.md) · [Jacobi transport](CYCLOTOMIC_IDEAL_DECODING.md#split-prime-code-lattices-at-and-near-half-rate)

## The mixed coefficient step

For a candidate nonzero \(x\) with \(q(x)\le1\), use its denominator ideal \(A=\{a\in R:ax\in R\}\), whose norm is at most \(H\). Remove root rotations and descend the quadratic tower until both components of \(x=u+\zeta v\) are nonzero. At a single-component step the denominator is extended from the smaller field, so its normalized absolute norm \(N(A)^{1/n}\) stays constant. In the rational case a nonintegral number would have normalized denominator at least two, and the only nonzero rational integers through one are \(\pm1\).

Write \(m\) for the first mixed degree, \(F\) for its degree-\(m/2\) subfield, and \(H_m\) for the denominator norm at that level. Put \(C=A_m\cap O_F\) and \(z=H_m^{-4/m}\). Since \(O_F/C\) injects into the denominator quotient, \(N_F(C)\le H_m\). For each component \(w\in\{u,v\}\), we have \(Cw\subseteq O_F\). Set \(b=w\bar w\), which is positive under every embedding of \(F\). For every integer polynomial \(P\) of degree \(k\) with \(P(b)\ne0\), the nonzero ideal \(P(b)(C\bar C)^k\) is integral. Consequently
\[
                 \operatorname{GM}|P(b)|\ \ge\ z^k ,
\]
where GM is over all embeddings of \(F\). Also \(\operatorname{AM}(b)=q_F(w)\).

Suppose \(q_F(w)\le1/2\). We prove \(b=1/2\). We have \(z>(100/123)^4>1/3\), so the norm bound rules out \(b=1/3\). The polynomial \(5t^2-5t+1\) cannot vanish at \(b\). Its roots generate \(\mathbb Q(\sqrt5)\), which ramifies at 5, whereas the dyadic cyclotomic field is unramified there. If \(b\ne1/2\), all four factors below obey the norm bounds. Define
\[
   h(t)=\frac{279+2t}{280},\qquad
   R_0(t)=\frac{t^{24}|2t-1|^4\,|5t^2-5t+1|\,|3t-1|}{h(t)^{7967}}.
\]
The numerator has total degree \(31\). By AM–GM, \(\operatorname{GM}h(b)\le h(\operatorname{AM} b)\le1\), while the numerator has geometric mean at least \(z^{31}\). But the certificate below gives \(R_0(t)<(100/123)^{124}\) for all \(t\ge0\). Taking geometric means contradicts \(z>(100/123)^4\). Thus a component of cost at most \(1/2\) has cost exactly \(1/2\) and \(w\bar w=1/2\). Since both nonzero costs add up to at most one, both components satisfy this identity.

The remaining quartic classification from the earlier proof applies. In detail \(m\ge4\) since \(w^2=1/2\) has no rational solution. Multiplying \(w\) by \(1+i\) cancels its dyadic denominator, and the denominator of \((1+i)w\) in \(F\) has norm at most \(H_m/2^{m/4}\). Its normalized denominator is strictly below \(1.23^2/\sqrt2<2^{1/4}\). The parity-independent bound forces this unit-circle element to be a root of unity. Hence \(x\), up to a root of unity, is \((1+\zeta_{2m}^j)/(1+i)\) for odd \(j\), with normalized denominator \(2^{1/2-1/m}\). For \(m\ge8\) this is at least \(2^{3/8}>1.23\), so \(m=4\). In each of the \(n/4\) quartic blocks there are exactly 16 nonintegral words of cost one, with the indicated denominator. [Denominator and quartic block details](SMALL_DENOMINATOR_SVP.md#the-only-extra-shell-before-the-odd-threshold)

## The exact rational certificate

Off its zeros the logarithmic derivative of \(R_0\) is
\[
 \frac{24}{t}+\frac{8}{2t-1}+\frac{10t-5}{5t^2-5t+1}
              +\frac{3}{3t-1}-\frac{15934}{279+2t}.
\]
Its numerator over a common denominator has degree at most five. On each of the five intervals \((j/10^6,(j+1)/10^6)\) for
\[
                 j=229302,\ 304458,\ 381043,\ 647674,\ 816196
\]
the logarithmic derivative is positive at the left endpoint and negative at the right, with no pole between. These five distinct zeros exhaust its critical points. The function vanishes at the positive zeros of its numerator, at zero and in the limit at infinity. Thus it suffices to check the five intervals.

On each interval bound each absolute numerator factor by its larger endpoint value and the denominator by its smaller endpoint value. The quadratic is monotone on each interval since its only turning point is \(1/2\). Dividing the five resulting upper bounds by \((100/123)^{124}\) gives rational numbers strictly below \(98/100,\ 47/100,\ 90/100,\ 96/100,\ 98/100\), respectively. These are integer comparisons. The exponent \(7967=31\cdot257\) lets the proof use the affine denominator \(h\) in place of an exponential. [Exact certificate with Python's standard library](../code/experiments/denominator_auxiliary_certificate.py)

An intermediate bound has a shorter verification. Use \(F(t)=t^{13/16}|2t-1|^{3/16}\exp((7/4)(1/2-t))\) and let \(B\) be the larger of its values at \((15\pm\sqrt{43})/28\). The logarithmic derivative has just these two zeros, so \(\sup F=B\). If \(b\ne1/2\) and \(\operatorname{AM}b\le1/2\), the two norm bounds give \(z\le\operatorname{GM}F(b)\le B\). This yields the cutoff \(B^{-1/4}=1.22140782\ldots\) using only \(t\) and \(2t-1\).

## Earlier methods and remaining range

Auxiliary logarithms of integer polynomials are a classical tool for bounding the trace of totally positive algebraic integers. Here the denominator ideal supplies the factor \(z^{\deg P}\) in the norm constraint, and the dyadic field excludes the roots of the useful quadratic. The rational certificate checks the optimized inequality independently of how its coefficients were found. [Smyth's work on small trace](https://www.numdam.org/article/AIF_1984__34_3_1_0.pdf) · [Construction of explicit auxiliary functions, §2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/029C46294DEFED663A0BC6F9320BC674/S1446788711001030a.pdf/the-trace-problem-for-totally-positive-algebraic-integers.pdf#page=4)

Amoroso–Dvornicich's Weil-height bound for the union of the dyadic fields already implies \(H^{1/n}\ge2^{1/4}\) when \(x\) is a nonroot and \(x\bar x=1\). In that case the infinite places contribute zero to the logarithmic Weil height \(h_{\rm W}(x)=(\log H)/n\). In the general coefficient unit ball, some archimedean absolute values can exceed one, and \(h_{\rm W}(x)=(\log H)/n+n^{-1}\sum_\sigma\log^+|\sigma x|\). Thus the height bound alone does not yield the full coefficient shell. If the least conductor after a root-of-unity rotation is divisible by eight, Ishak, Mossinghoff, Pinner and Wiles give \(h_{\rm W}(x)\ge0.210291>\log(1.23)\). This yields a stronger denominator bound on the unit circle in that case. [Amoroso–Dvornicich](https://doi.org/10.1006/jnth.1999.2451) · [Andrews–Petsche, dyadic specialization in Theorem 10](https://msp.org/ant/2020/14-7/ant-v14-n7-p10-p.pdf#page=9) · [Ishak et al., Theorem 1(ii)](https://www.math.ksu.edu/about/personal/pinner/RevisedAmoroso.pdf#page=3)

For odd denominators the exact best uniform shell cutoff remains between \(1.23\) and \(7937^{1/32}=1.32392768\ldots\). In degree 32 the latter index gives extra nonintegral vectors of squared length one. The best cutoff for the *numerical minimum* can be larger, though it is at most \(193^{1/16}=1.38946410\ldots\) by a degree-16 ideal with squared minimum \(173/193\). Both examples retain their energy and normalized denominator throughout the dyadic extensions. [Exact coset checks and explicit elements](../code/experiments/odd_denominator_obstruction.py)
