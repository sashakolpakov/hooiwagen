# The minimum under independent orientations of reciprocal checks

Let \(n\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), and let \(p\equiv1\pmod {2n}\) be prime. Pair the \(n\) primes above \(p\) by complex conjugation. An orientation selects one prime in each of the \(n/2\) pairs. Its product \(J\) is the lattice of coefficient words vanishing at the selected roots. Write

\[
  \mu_p(J)=\min_{0\ne x\in J}\frac{1}{np}\operatorname{Tr}_{K/\mathbb Q}(x\bar x),
  \qquad K=\mathbb Q(\zeta_{2n}).
\]

This is the squared coefficient minimum divided by \(p\). The identity \(J\bar J=pR\) makes this normalized metric integral unimodular. All logarithms below are natural.

**Theorem.** Fix \(L>1\) and set \(c=\log(1.23)\). Uniformly for every split prime \(p\le n^L\), sample all orientations independently with probability \(1/2\). For every fixed \(0<a<c/(L\log 2)\),

\[
 \Pr\{\mu_p(J)\le(\log n)^a\}
 \ \le\ \exp\!\left[-\left(\frac{c}{2L}-\frac{a\log 2}{2}+o(1)\right)
                    \frac{n\log\log n}{\log n}\right].                 \tag{1}
\]

For \(0<a<c/(L\log 3)\), the same estimate with \(\log 3\) in place of \(\log 2\) bounds the probability that **any representative of the ordinary class of \(J\), in any positive integral invariant metric, has a nonzero vector of squared length at most \((\log n)^a\)**. The respective thresholds are approximately \(0.299/L\) and \(0.188/L\).

Both conclusions still hold with arbitrary orientations fixed outside any positive fraction of the pairs, provided the remaining bits are independent and their probabilities lie in a fixed interval \([\epsilon,1-\epsilon]\), \(0<\epsilon\le1/2\). In particular the estimate concerns the specified distribution of codes at each prime. It uses no equidistribution hypothesis for prime ideal classes.

## Probability carried by one class

If two orientations at Hamming distance \(d>0\) yield the same ordinary class, then \(J/J'=(u)\) and \(u\bar u\) is a totally positive unit. By Weber's unit signature theorem in this tower, it is the square of a real unit. Dividing \(u\) by that unit gives a generator \(v\) with \(v\bar v=1\). Its denominator ideal has odd norm exactly \(p^d\), because each changed pair contributes one distinct negative prime valuation of size one. The ideal quotient is nontrivial, so \(v\) is not a root of unity. The odd-denominator unit-shell bound gives \(p^d\ge1.23^n\). Consequently every class fiber is a binary code of minimum distance at least \(D=\lceil cn/\log p\rceil\). [Odd denominator certificate](DENOMINATOR_SHELL_REFINEMENT.md) · [Weber unit argument](CLASS_COFACTOR_HEIGHT.md)

Let \(M\) be the number of active pairs and \(t=\lfloor(D-1)/2\rfloor\). Set \(t'=\min(t,M)\) and \(\rho=\epsilon/(1-\epsilon)\). The radius-\(t'\) Hamming balls around the active-bit strings in any fixed class fiber are disjoint. The probability of each string at distance \(j\) from a center is at least \(\rho^j\) times the center's probability, by the product law. Thus every ordinary class has probability at most

\[
             \left(\sum_{j=0}^{t'}\binom Mj\rho^j\right)^{-1}.        \tag{2}
\]

When \(M\ge\delta n\) for fixed \(\delta>0\), take \(j=cn/(2L\log n)+O(1)\le t'\), rounding down sufficiently. Since \(\binom Mj\ge(M/j)^j\), the log denominator of (2) is at least \((c/(2L)+o(1))n\log\log n/\log n\). More generally, \(M\ge\delta n/(\log n)^b\), \(0\le b<1\), gives coefficient \(c(1-b)/(2L)\).

## Classes supporting a short vector

For \(x\ne0\) measured in the normalized metric on \(J\), set \(h=x\bar x/p\) and \(B=(x)J^{-1}\). Then \(h\in R\) is totally positive, \(B\) is integral with class \([J]^{-1}\), and \(B\bar B=(h)\). In general a positive integral invariant metric on a fractional representative \(I\) has a parameter \(\alpha\in K^+\) with \(\alpha I\bar I\subseteq R\). Indeed the coefficients of \(\alpha x\bar y\) are integer pairings with the scalar translates of \(y\). A word now yields \(h=\alpha x\bar x\in R\) and \(B=(x)I^{-1}\) with \(B\bar B\mid(h)\). In both cases the normalized trace of \(h\) equals the given squared length. [Hermitian value and cofactor criterion](IDEAL_CLASS_MINIMUM.md)

The number of possible \(h\) of normalized trace at most \(T\ge1\) is at most \(\exp(O(T^2\log^2(2n)))\). For a direct count, positivity makes the power-basis coefficients the cosine Fourier means of a positive measure of total mass at most \(T\) on the \(n\) odd roots. Add a zero atom and divide by \(T\) to get a probability measure. An empirical average of \(O(T^2\log(2n))\) samples approximates every coefficient, after rescaling, within \(1/3\) simultaneously with positive probability by Hoeffding's inequality. Rounding then recovers the integral coefficients. Counting the ordered samples proves the estimate. [Fourier counting and deterministic listing](FOURIER_SQUARE_RECOVERY.md)

For each such \(h\), AM–GM gives \(N_K(h)\le T^n\). Every odd prime ideal has norm at least \(2n+1\), since reduction modulo it preserves the order \(2n\) of \(\zeta_{2n}\). At a nonfixed conjugate pair with common exponent \(u\) in \((h)\), the equality \(B\bar B=(h)\) allows \(u+1\le 2^u\) allocations; a fixed prime has no choice. The pair charges at least \(2u\log(2n+1)\) against \(\log N_K(h)\). Hence equality allows at most

\[
                  \exp\!\left(\frac{(\log 2)n\log T}{2\log(2n+1)}\right)
\]

cofactors. For the divisibility variant, a nonfixed pair permits \(\binom{u+2}{2}\le3^u\) allocations, by recording how \(u\) identical objects are assigned to the two sides or unused. A fixed odd prime of exponent \(u\) permits \(\lfloor u/2\rfloor+1\le3^{u/2}\) allocations. The unique dyadic prime contributes at most \(1+n\log_2 T\). Thus divisibility costs the same exponential bound with \(\log 3\) and this additional polynomial factor. Each resulting ideal determines one ordinary class.

Multiply these class counts by (2). For \(T=(\log n)^a\), the Fourier counting term and the dyadic factor have logarithms \(o(n\log\log n/\log n)\). This proves (1) and the metric-uniform version. The same calculation applies with the stated smaller number of active pairs by replacing \(c/L\) by \(c(1-b)/L\).

The [one-fiber switch theorem](HALF_RATE_CONJUGATE_SWITCHES.md) gives exact decoding for changes above a bounded number of lower reciprocal pairs. Its structured families can have bounded normalized minimum. The [uniform ideal-class minimum theorem](IDEAL_CLASS_MINIMUM.md) draws directly from a much larger group of ideal classes. This argument accounts for the multiplicities with which full check orientations sample those classes. The bounds concern the energy parameter of bounded-shell methods and leave the runtime of exact SVP on a random orientation open.
