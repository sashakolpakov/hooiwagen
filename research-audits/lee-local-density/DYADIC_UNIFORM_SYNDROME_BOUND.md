# Uniform syndromes in finite dyadic quotients

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\ge2\) a power of two. Equip \(R^r\) with ordinary squared coefficient length \(q_0\). Let \(F:R^r\to G\) be a surjective \(R\)-linear map to a finite module of order a power of two. Suppose every nonzero element of its kernel has squared length greater than \(B\ge1\). For a uniform \(b\in G\), set

\[
P=\Pr[\exists x\in R^r\text{ with }F(x)=b,\ q_0(x)\le B].
\]

There is a constant \(C_r\) depending only on the rank such that

\[
P\le \min\left\{1,\left[C_r\left(B^{-1/2}+
\frac{B^{(r-1)/2}}{n^{r/2}}\right)\right]^n\right\}.
\]

In particular \(\log(1/P)/n\to\infty\) when \(B\to\infty\) and \(B=o(n^{r/(r-1)})\) for fixed \(r>1\). For \(r=1\) the same conclusion holds for every \(B\to\infty\) as \(n\to\infty\). The range includes the growing block-floor budget \(B=o(n)\) at every fixed rank.

## Proof

Write \(i=X^{n/2}\), \(h=\lfloor\log_2 B\rfloor\). Every embedding sends \(1+i\) to a number of modulus \(\sqrt2\). By Parseval the word \((1+i)^he_1\) has squared coefficient length \(2^h\le B\), so \((1+i)^hF(e_1)\ne0\). The annihilator of \(F(e_1)\) has index a power of two. The unique prime above two is \(\pi R=(1-X)R\), with ideal norm two and \(2R=\pi^nR\). Since \((1+i)^2=2i\), its valuation is \(n/2\). Unique ideal factorization gives \(\operatorname{Ann}(F(e_1))=\pi^eR\) with \(e>hn/2\). Thus

\[
|G|\ge |RF(e_1)|=2^e>2^{hn/2}\ge(\sqrt{B/2})^n.
\]

For \(D=rn\), center a unit cube at each affordable integer vector. The cubes have disjoint interiors and lie in the Euclidean ball of radius \(\sqrt B+\sqrt D/2\). The unit ball volume is at most \((2\pi \mathrm e/D)^{D/2}\), giving at most \([\sqrt{2\pi \mathrm e}(1/2+\sqrt{B/D})]^D\) words. Each word represents one syndrome. Divide by \(|G|\) and apply \((u+v)^r\le2^{r-1}(u^r+v^r)\) to obtain the bound.

For bounded \(B\ge2\), the index bound is at least \(2^{n/2}\). At most \(\lfloor B\rfloor\) coordinates are nonzero and each is bounded by \(\sqrt B\), so there are \(n^{O_r(B)}\) words and \(P\le\exp[-\Omega(n)]\). For \(1\le B<2\), reduction modulo \(\pi\) on one lane gives index two and a word in each class.

## Scope

This extends the unary dyadic replacement test in the [prime-supply audit](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md) to all finite dyadic quotient modules at fixed track count. It concerns a uniform target in the full image, strict protection against short homogeneous words, and ordinary coefficient energy. For a target law with largest point mass \(m_0\), the count instead gives \(P\le m_0\,\#\{x:q_0(x)\le B\}\). A syndrome chosen using the instance can concentrate on represented targets.
