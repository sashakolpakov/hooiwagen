# Complementary cyclic sections and the original minimum

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(\|x\|^2=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\). The power basis is orthonormal. Suppose \(t\) is a positive even integer and \(qh=t^n+1\) with \(q,h>1\). For \(m=q,h\) let \(P_m=(m,\zeta-t)\), and put
\[
    V_m=R+\mathbb Z(1,t,\ldots,t^{n-1})/m
\]
in coefficient coordinates. The physical objective is the coefficient norm of a nonzero word of \(V_q\), or its restriction to the nonzero labels \(V_q/R\).

## Exact transport and the large-base reduction

Evaluation at \(t\bmod m\) gives \(R/P_m=\mathbb Z/m\) and \(V_m=P_m^\#=\bar P_m^{-1}\). The first equality with the dual follows directly by pairing each coefficient vector with \((1,t,\ldots,t^{n-1})\); the second uses \(R^\#=R\) and trace duality for ideals. For the product of the complementary ideals,
\[
                        P_qP_h=(t-\zeta)R .
\]
Indeed integer evaluation of a product at \(t\) is divisible by \(qh\), which is independent of the chosen representative modulo \(X^n+1\). The kernel at this modulus is \((t-\zeta)R\), and both ideals have norm \(qh\). The argument includes common prime divisors of \(q,h\).

Thus multiplication by \(t-\bar\zeta\) identifies \(V_q\) with \(\bar P_h\). On the latter ideal the exact squared cost is \(\|y/(t-\bar\zeta)\|^2\); its zero-label sublattice is \((t-\bar\zeta)R\). The two physical inequalities are
\[
 \frac{\|y\|^2}{(t+1)^2}\le \left\|y/(t-\bar\zeta)\right\|^2
                   \le \frac{\|y\|^2}{(t-1)^2}.
\]
Write \(\mu=\mu(P_h)=\mu(\bar P_h)\); this is an integer with \(\mu\le h^2\). If \(t>8h^2+8\), then \((t+1)^2/(t-1)^2<1+1/h^2\). Hence every first word of \(V_q\) maps to an ordinary first of \(\bar P_h\). Its grade in \(V_q\) is below one, so every such word has nonzero label. Conversely, from the **complete** ordinary first shell of \(P_h\), conjugate its elements, divide by \(t-\bar\zeta\), and reprice exactly. This gives the complete first shell on the original cyclic input. The work beyond the shell acquisition is polynomial per listed word. The earlier small-complement and carry-ball tests need distinct hypotheses. [Scalar carry precedents](PATH_RADIX_COMPLEMENT.md)

In particular, given **any** split prime \(P=(p,\zeta-a)\), choose the first even \(t>8p^2+8\) congruent to \(a\bmod p\), and set \(h=p,\ q=(t^n+1)/p\). This constructs the cyclic input deterministically using \(O(n\log(2p))\) bits per large scalar. One returned shortest word, or a minimizing label followed by coefficient centering, gives an actual shortest word of \(P\). Thus this well-separated single-radix subclass contains every unweighted unary split-prime ideal search in the stated one-way sense.

## High normalized minima with a recovered complement

In the cyclic metric the squared determinant scale is \(q^{-2/n}\). It follows from the two inequalities that
\[
 \frac{(t^n+1)^{2/n}}{(t+1)^2}\frac{\mu}{h^{2/n}}
   \ \le\ \frac{\mu(V_q)}{q^{-2/n}}\
   \le\ \frac{(t^n+1)^{2/n}}{(t-1)^2}\frac{\mu}{h^{2/n}}.
\]
In particular the normalized minima agree up to factors \(1+O(1/t)\). There are polynomial-bit split primes with \(\mu(P)/p^{2/n}=\Theta(n^{1/2+\delta})\), for an absolute \(\delta>0\), on which a deterministic polynomial-bit reader given just \((p,a)\) certifies and lists the whole ordinary first shell. Their class stabilizers are trivial. Using those source primes above gives unary scalar cyclic inputs with the same order of normalized minimum, a binary-large complementary modulus, and a complete polynomial-bit search in written cyclic coordinates. [Split-prime family and complete shell reader](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md)

This family also works in a hidden signed chart. Given only a rational Gram and the dyadic mark up to marked similarity, the dual Gram content gives \(q\) and the two-dimensional discriminant gives the polynomial with roots \(t,t^{-1}\bmod q\). On the constructed family \(h<\sqrt t,\ q>t^{n-1/2}\), so \(t<q^{1/3}\) at every \(n\ge4\). The binary small-root search recovers this residue in a polynomial list, and its integral unit-vector readout recovers an actual cube and signed track coordinates. Try both orientations, the signed coordinate choices specified by that theorem, and every relevant small integer root (take the positive residue, test the growth bound and \(q\mid t^n+1\)). Compute \(h=(t^n+1)/q\), require prime \(h\), normalize the unary generator to initial tap one, and verify the full progression, the exact chart, and the large-base inequality. An accepted complete-shell certificate at \((h,t\bmod h)\) then solves the original input in its actual chart. The true branch passes on the stated family. Every rejected branch incurs only the bounded trials of those two readers. For these unary inputs the hidden-chart reader also has a deterministic polynomial-bit classical implementation using marked isometry to the standard trace lattice. The shell reader and repricing have the same classical bit bound. [Hidden chart and complete cost](HIDDEN_CYCLIC_CUBES_FROM_THE_DUAL_GRAM_AND_A_SMALL_EIGENVALUE.md)

## Ordinary similarity distinguishes the two sides

For an ordinary rational Gram let \(c\) be the positive rational gcd of all its bilinear entries in an integral basis. It is unchanged by unimodular basis changes. For \(P_m\), \(c=1\): at a prime not dividing \(m\) the reduction is full, while at a prime dividing \(m\) it is the hyperplane orthogonal to the vector of unit taps. The reduction is surjective onto that hyperplane by correcting the first coordinate by a multiple of the prime. Since \(n-1>n/2\), the hyperplane cannot be totally isotropic for the nondegenerate dot product. For \(V_m\), \(c=1/m\): \(m\sum_j(t^j/m)^2\) is integral because \(t^2-1\) is a unit modulo \(m\) and \(t^{2n}=1\bmod m\); all pairings of its displayed generators lie in \(m^{-1}\mathbb Z\), including \(1/m\) itself. Here the order of \(t\) modulo each prime dividing \(m\) is \(2n\), by dyadicity and oddness.

The ordinary similarity invariant \(\det(\mathrm{Gram})/c^n\) therefore equals \(m^2\) on \(P_m\) and \(m^{n-2}\) on \(V_m\). For \(n\ge8\), the **unweighted** complementary ideal cannot be similar to the unweighted cyclic cube at the same modulus, even if the mark may change. For \(n\ge4\), the complementary ideal in its **actual transported metric** is similar to an unweighted native cyclic \(V_h\) only if \(q=h\). This follows by comparing \(q^{n-2}\) and \(h^{n-2}\).

Degree four is sharp for the unweighted comparison. Put \(E=\mathbb Q(i)\), \(i=\zeta^2\), \(\tau(\zeta)=-\zeta\), and \(I=\bar P_h\). Its contraction to \(\mathbb Z[i]\) is the Gaussian evaluation ideal of norm \(h\) at \(i\mapsto t^{-2}\bmod h\). Gaussian Euclid gives a generator \(b\). The ideals \(I,\tau I\) are coprime because their evaluations of \(\zeta\) differ by the unit \(2t^{-1}\bmod h\). The extension of \((b)\) is contained in both, and its norm \(h^2\) gives \(I\tau I=bR\). Thus \(b\,\tau(V_h)=I\), with constant squared scale \(b\bar b=h\). At every degree a \(K\)-linear identification with the same orientation \(I^{-1}\to I\), even before comparing metrics, requires \(I^2\) principal.

## Ordinary first ties can have different physical costs

Take \(n=8,h=17,\ t=3\bmod17\); \(3\) has order \(16\). Two words of \(P_h\) are \(f=1+\zeta+\zeta^4\) and \(g=\zeta^3+\zeta^5-\zeta^6\), by the evaluations \(1+3-4=0,\ -7+5+2=0\). No nonzero integral word of grade at most two can vanish, since distinct powers with exponents in \([0,7]\) never agree up to sign. Both words are firsts of grade three. Their lag-one pairings \(\langle y,\zeta y\rangle\) equal \(1\) and \(-1\), respectively. For \(y\) from this pair the transported cost of \(\bar y\), multiplied by \(t^2\), is
\[
         3+\frac{2\langle y,\zeta y\rangle}{t}+O(t^{-2}).
\]
Indeed expand the two geometric series for \(|1-\zeta/t|^{-2}\); the absolute tail is at most \(3\sum_{k\ge2}(k+1)t^{-k}\). For sufficiently large even \(t=3\bmod17\) the image of \(f\) is strictly more expensive. On the smaller unweighted cube \(V_{17}\), all nonzero labels form one root orbit and have grade \(\sum_{j=1}^{8}j^2/17^2=204/289<1\). This example separates obtaining an ordinary complementary first from selecting a physical first in the original cyclic input.
