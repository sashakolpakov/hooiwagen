# Prime divisors and relative norm equations for words in a dyadic ideal

Let \(K=\mathbf Q(\zeta_{2n})\) for a power of two \(n\ge4\), let \(c\) denote conjugation, and put \(\tau\zeta=-\zeta,\ \rho=\tau c,\ F=K^\rho,\ B=F^c\). Thus \([F:\mathbf Q]=n/2\) and \([B:\mathbf Q]=n/4\). Write \(R=O_K\). Let \(I\) be a fractional ideal with its original metric. For nonzero \(x\in I\), its integral cofactor is \(C=(x)/I\). Write \(\Delta=(1-\tau)(1-c)\) in multiplicative notation. Let \(\mathcal S\) contain the rational primes congruent to \(1\) or \(n-1\) modulo \(2n\), and \(C_{\mathcal S}\) denote the part of \(C\) above them.

Form \(V=N_{K/F}C\) and its integral divisor \(J_x=V/(V+cV)\). Then \(J_x\) is coprime to \(cJ_x\). Norm followed by extension gives \(VR=C\,\rho C\), so
\[
                \Delta C=(J_x/cJ_x)R.
\]
Consequently \(J_xR\) is the positive part of \(\Delta C\), meaning the ideal with precisely its positive exponents. The group of \(F/\mathbf Q\) is cyclic and its unique involution is conjugation. At an unramified prime of \(F\) of residue degree greater than one, the decomposition group therefore contains conjugation. No such place can support \(J_x\). The unique dyadic place is likewise fixed by conjugation. The remaining primes split in \(F\), equivalently their Frobenius in \(K\) is \(1\) or \(\rho\), with residues \(1,n-1\). It follows directly from \(J_x\mid V\) that
\[
                     N_K C_{\mathcal S}\ \ge\ N_F J_x.                  \tag{1}
\]
This concerns the product of the prime powers in the two progressions. They can occur at several different rational primes. The mixed derivative and its cancellation at high residue degrees were previously used in the [split-interval construction](AN_INTERVAL_OF_PRIME_DIVISORS_BEYOND_EVERY_SMALL_PRIME_PRODUCT_CHART.md).

## The auxiliary ideal and the original word

Apply the [complementary-field phase algorithm](MINIMUM_INDEX_ISOMETRIC_PHASES_IN_THE_OTHER_HALF_FIELD.md#an-exact-smaller-field-search) to \(U=I/cI\), with its coefficient metric. It satisfies \(UcU=R\) regardless of the original weight. The auxiliary ideal \(W=(U/\tau U)\cap F\) has extension \(\Delta I\). For numerical \(X\ge1\) the cited algorithm lists every pair \(J,w\) with
\[
  N_FJ\le X,\quad (J,cJ)=1,\quad (w)=WJ/cJ,\quad w\in F,\quad w\,cw=1.
\]
Here \(J\) is integral and the principal-ideal equality is in \(F\). The algorithm costs \(\operatorname{poly}(n,X,\beta)\) deterministic bit operations and returns \(O(X^2)\) pairs. The predecessor proves these prices by enumerating the eligible split primes, using the bounded restricted Euler product at exponent two, and applying prescribed generation. There are at most two generators per ideal, opposite in sign. Under \(X^4\le5^{n/4}\) there is at most one pair of signs in the whole list. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

To interpret this list in the original coordinates, use \(z=N_{K/F}x=x\rho x\). Then \(\Delta x=z/cz\). For any returned \(w\), compute \(t=1+w\) if \(w\ne-1\); for \(w=-1\) take a nonzero anti-real element of \(F\) by linear algebra. In both cases \(t/ct=w\). Attach the quadratic conditions
\[
                          x\rho x\in tB.                                \tag{2}
\]
If \(J=J_x\), the true \(\Delta x\) is one of its listed generators. Conversely any nonzero \(x\in I\) satisfying (2) has \(\Delta x=w\), so \(\Delta C=(J/cJ)R\) and uniqueness of reduced positive and negative parts gives \(J=J_x\). Thus the union of the listed conditions describes exactly the original words with \(N_FJ_x\le X\). This use of the auxiliary ideal requires no assumption that \(x/cx\) belongs to \(U\).

There is a second way to obtain the same conditions through a larger budget. Fix rational \(1<T<\sqrt2\,3^{4/27}\). Apply the [two-Frobenius phase list](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md) in \(K\) at the written center \(\Delta I\). The logarithmic valuation distance between a true \((\Delta x)\) and this center is \(4\log N_FJ_x\): numerator and denominator are coprime extensions of equal norm \((N_FJ_x)^2\). The imported algorithm therefore acquires all conditions through \(X=T^{n/4}\) in zero-error expected quantum time \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\). Filter the phases for \(\rho w=w\), recover the reduced positive ideal by ideal sum and division, contract it to \(F\), and compare \(N_FJ\) by its fourth power with \(T^n\). All these tests use the original center and polynomial bit work per output. The earlier [arbitrary-center application to signed ideal intervals](AN_INTERVAL_OF_PRIME_DIVISORS_BEYOND_EVERY_SMALL_PRIME_PRODUCT_CHART.md#quantum-recognition-without-an-interval-assumption) also uses this phase list.

## Original subideals retained by a nontrivial label

A nontrivial listed \(J\) yields a proper restriction of the original ideal for every word satisfying its equation. Choose any \(Q\mid J\), write \(a=v_Q(J)\), and factor \(QR\). For the classical enumeration the factorization is already available. On the quantum path one may use verified integer factoring of \(N_FJ\), ideal decomposition over its primes and exact valuation tests, within the stated expected clock. Since \(J\mid N_{K/F}C\), there are two cases.

* If \(QR=P\) is inert, then \(2v_P(C)\ge a\). The one subideal \(P^{\lceil a/2\rceil}I\) retains every such word.
* If \(QR=P\,\rho P\) splits, then \(v_P(C)+v_{\rho P}(C)\ge a\). At least one of \(P^{\lceil a/2\rceil}I,(\rho P)^{\lceil a/2\rceil}I\) contains the word.

Both alternatives in the split case are included. The index of each restriction is at least \((N_FQ)^{a/2}\). Thus a nontrivial compatible label can give a proper original subideal containing a searched-for shortest word, without being given that word or even a rational prime of its cofactor. Other labels can give empty equations or expensive children. The unit label produces (2) but no such cut. Neither phase acquisition nor restriction bounds the cost of solving all children through the original first grade.

## How large the label must be on most classes

In \(\mathcal H=(1-c)\operatorname{Cl}(K)\) the operation \(1-c\) is squaring, a permutation because the class number is odd. The class of \(I/cI\) is thus uniform when \([I]\) is uniform in \(\mathcal H\). Apply the [least-index bound for the complementary field](MINIMUM_INDEX_ISOMETRIC_PHASES_IN_THE_OTHER_HALF_FIELD.md#size-of-the-least-defect-over-canonical-classes) to this auxiliary ideal. Outside a fraction \(\exp(-\Omega(n))\) of \(\mathcal H\), **every** isometric phase has common-domain index at least \(n^{n/4}\exp(-O(n))\). For \(w=\Delta x\), the cited exact index formula on \(U\) gives \((N_FJ_x)^2\). Thus on these classes, simultaneously in every representative and every nonzero original word,
\[
                 N_K C_{\mathcal S}\ \ge\ N_F J_x\
                          \ge n^{n/8}\exp(-O(n)).                       \tag{3}
\]
All implied constants are absolute. This conclusion uses the prior class count with an auxiliary ideal, followed by (1). It needs no energy bound. In particular even the exponential-in-\(n\) budget of the quantum phase construction above is exceeded on these classes for all sufficiently large \(n\). Partial information from a small subset of the prime divisors can still be available. The [individual class-period test](COMPULSORY_ODD_PRIME_SYMMETRY_OF_ORIGINAL_WORD_COFACTORS.md) ensures at least one such prime at full measured period (\(b=n\)), without estimating its size.
