# Rational Möbius changes of a dyadic peak pencil

Alexander Kolpakov

Let \(n\ge4\) be a power of two, let \(\zeta\) have order \(2n\), and put \(K=\mathbb Q(\zeta)\), \(R=\mathbb Z[\zeta]\). Write \(j\) for complex conjugation, \(\tau(\zeta)=-\zeta\), and \(K^+=K^{\langle j\rangle}\). For \(x\in R\), let \(\|x\|_2\) be the Euclidean norm of its coefficients in \(1,\zeta,\ldots,\zeta^{n-1}\). If \(W\) generates \(K\), write \(f_W\) for its monic minimal polynomial and \(\Delta_W=f_W'(W)\). The field tested by peak agreement is \(\mathbb Q((x\Delta_W)^{2n})\). [Peak agreement and field degree](CAYLEY_PEAK_AGREEMENT_DEGREE.md)

## Theorem

Suppose \(0<\|x\|_2<2^{-1/4}(1+\sqrt2)^{(n-2)/4}\). Consider every rational fractional-linear change

\[
W=\frac{A\zeta+B}{b\zeta+a},\qquad Aa-Bb\ne0,
\]

with the denominator scaled so that \(a,b\in\mathbb Z\) are coprime. If \(ab=0\), the field tested equals \(\mathbb Q(x^{2n})\). For \(ab\ne0\) and \(\max(|a|,|b|)\ge2\), it equals \(K\). For \(a,b\in\{1,-1\}\), it equals \(K^+\) when \(x^{2n}\in K^+\), and \(K\) otherwise. In particular, no such pencil enlarges the native Galois stabilizer of a bounded reading. The bound applies simultaneously to all pencils, including one chosen from the full input. Every polynomial coefficient bound satisfies the hypothesis in sufficiently large degree.

### Finite-prime bound

Set \(d=a+b\zeta\) and \(h=n-2\). Invertibility of the fractional-linear transformation gives \(n\) distinct conjugates of \(W\). Taking the product of the \(n-1\) conjugate differences, and using the derivative of \(X^n+1\), gives

\[
 \Delta_W=\frac{(Aa-Bb)^{n-1} n\zeta^{n-1}}{d^{n-2}N_{K/\mathbb Q}(d)}.
\]

Thus the tested field equals \(\mathbb Q((x/d^h)^{2n})\). If \(ab=0\), raising to the indicated power removes the root-of-unity factor from \(d\), proving the first assertion.

If a nonidentity \(\sigma\in\operatorname{Gal}(K/\mathbb Q)\) fixes the powered value, then

\[
 (\sigma x)d^h=\eta x(\sigma d)^h,\qquad \eta^{2n}=1.
\]

At any odd prime ideal \(P\mid d\) above \(p\), coprimality gives \(p\nmid b\). Reduction sends \(\zeta\) to \(-a/b\in\mathbb F_p\), an element of exact order \(2n\) since its \(n\)-th power is \(-1\) and \(n\) is dyadic. Thus \(P\nmid\sigma d\) for every \(\sigma\ne1\). The displayed identity forces \(v_P(x)\ge h v_P(d)\). At the unique dyadic prime \(\pi=1-\zeta\), the valuation of \(d\) is zero for mixed parity and one for odd \(a,b\), since \(d=(a+b)-b\pi\) and \(v_\pi(2)=n\). As \(N(d)=a^n+b^n\), multiplying the odd-prime bounds and applying Parseval and AM–GM yields

\[
 \left(\frac{a^n+b^n}{2}\right)^{n-2}\le |N(x)|\le
 \left(\frac1n\sum_\rho |\rho x|^2\right)^{n/2}=\|x\|_2^n.
\]

Consequently \(\max(|a|,|b|)\le 2^{1/n}\|x\|_2^{1/(n-2)}\). A maximum of at least two requires \(\|x\|_2\ge2^{(1-1/n)(n-2)}\), already above the theorem's cutoff.

### Archimedean bound for the four remaining denominators

For \(a,b=\pm1\), \(j(d)/d=\pm\zeta^{-1}\), so \(j\) fixes the transformed powered value exactly when it fixes \(x^{2n}\). If either \(\tau\) or \(j\tau\) fixes the transformed powered value, absolute values in the stabilizer identity give, at every embedding \(\rho\),

\[
 \frac{|\rho x|}{|\rho\tau x|}=
 \left(\frac{|a+b\rho\zeta|}{|a-b\rho\zeta|}\right)^h.
\]

Among the \(n/2\) pairs of embeddings exchanged by \(\tau\), at least \(n/4\) have smaller unsigned base ratio at most \(\sqrt2-1\). Indeed, take the odd multiples of \(\pi/n\) in \([3\pi/4,5\pi/4]\). There are \(n/4\) for \(n\ge8\), each in a separate pair, and for \(n=4\) both endpoints qualify. Switching the sign of \(ab\) simply interchanges a ratio with its inverse. In any such pair of magnitudes \(u,v\),

\[
 \frac{uv}{(u^2+v^2)/2}=\frac{2}{u/v+v/u}\le2(\sqrt2-1)^h.
\]

For every other pair the quotient is at most one. The displayed bound is below one for \(n\ge4\). AM–GM over the pair means gives

\[
 1\le |N(x)|\le \|x\|_2^n[2(\sqrt2-1)^{n-2}]^{n/4}.
\]

This forces \(\|x\|_2\ge2^{-1/4}(1+\sqrt2)^{(n-2)/4}\). The Galois group is \(\langle j\rangle\times C_{n/2}\), whose cyclic factor consists of the automorphisms with exponents \(1\pmod4\) and has unique involution \(\tau\). Any subgroup not contained in \(\langle j\rangle\) contains \(\tau\) or \(j\tau\), by taking an order-two power if necessary. The only possible remaining nonidentity stabilizer is therefore \(j\), proving the theorem.

## Boundaries and the programmed control

In degree two the exponent \(h\) is zero, so every rational Möbius change preserves the native tested field. At \(n\ge4\) a norm bound matters even for \(d=1+\zeta\). Taking \(x=d^{n-2}\) makes the new tested field rational, while the original powered value has unequal absolute values at a pair of embeddings exchanged by \(\tau\).

The degree-four control uses \(x=128+\zeta_8\) and a separately supplied local eigenvalue table for each tested location. One such table at \(p=41\) sends the ordered roots \((3,14,27,38)\) to \((0,1,2,13)\). Their cross-ratios are \(21\) and \(5\) modulo 41, respectively, excluding any Möbius transformation on that table. There is also a direct global check despite the large coefficient. Modulo 17, the prime \(P=(17,\zeta_8-8)\) alone divides \(x\), to valuation one since \(v_{17}(128^4+1)=1\). For every nonidentity \(\sigma\), \(v_P(\sigma x/x)=-1\), whereas \(h\,v_P(\sigma d/d)\) is even. Thus the programmed success uses freedom beyond any single rational Möbius pencil even on this particular reading. Trace independently checked the programmed table and this valuation argument. [Local replay](../../../code/research-audits/dyadic-single-row/local-cayley-peak-check/check.py) · [Recorded results](../../../code/research-audits/dyadic-single-row/local-cayley-peak-check/result.txt) · [Joint local recovery](JOINT_LOCAL_CAYLEY_PEAK_RECOVERY.md)
