# A hidden Hermitian ideal in the exceptional CM subfield

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(c(x)=\bar x\), and \(\sigma(\zeta)=-\zeta\). Set \(\kappa=c\sigma\), \(F=K^{\langle\kappa\rangle}\), and \(F^+=F^{\langle c\rangle}\). The field \(F\) is cyclic CM of degree \(n/2\). An invertible Hermitian ideal is a pair \((I,\alpha)\) with \(\alpha\) totally positive in \(K^+\) and \(\alpha I\bar I=R\). Multiplication by \(u\in K^\times\) identifies it with \((uI,\alpha/(u\bar u))\). The squared metric is \(\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\). For a marked rank-one input, the orbit of any nonzero rational vector supplies field coordinates.

**Descent theorem.** Scalar extension identifies
\[
     \operatorname{WPic}(O_F)\ \simeq\ \operatorname{WPic}(R)^{\langle\kappa\rangle}.
\]
Given an invertible Hermitian ideal over \(R\), a deterministic polynomial-time algorithm tests membership in this fixed subgroup, constructs a representative of the underlying **unsquared** Hermitian class over \(O_F\), and gives an explicit marked isometry from its scalar extension to the input. The construction uses constructive isometry testing over CM-orders and quadratic Hilbert 90. The arithmetic at two ensures descent for the integral lattices. [Lenstra–Silverberg, Theorems 1.3–1.4](https://arxiv.org/html/1706.07373v3)

## Computing a compatible scalar

Compare \((I,\alpha)\) with \((\kappa I,\kappa\alpha)\) by the Lenstra–Silverberg algorithm. On success it produces \(b\in K^\times\) satisfying
\[
       b\kappa I=I,\qquad b\bar b=\kappa(\alpha)/\alpha .
\]
Thus \(b\kappa\) is a semilinear self-isometry. Its square \(\epsilon=b\kappa(b)\) preserves \(I\), has absolute square one, and is fixed by \(\kappa\). Every unit of absolute square one in a CM field is a root of unity. Here \(\mu(K)=\langle\zeta\rangle\), \(\kappa(\zeta)=\zeta^{n-1}\), and \(\gcd(n-2,2n)=2\). The fixed roots are \(1,-1\). Multiplying \(b\) by \(\zeta\) toggles the sign of \(\epsilon\). Use the choice with \(\epsilon=1\).

Find \(q\ne0\) with \(b=q/\kappa(q)\). Take \(q=y+b\kappa(y)\), trying the elements of a field basis. Some basis vector works because \(\kappa\) acts nontrivially. Form
\[
    J=q^{-1}I,\qquad \beta=\alpha q\bar q,\qquad C=J\cap F .
\]
Then \(\kappa J=J\), \(\beta\in F^+\), and \(\beta J\bar J=R\). At an unramified prime of \(F\), all valuations of \(J\) on the lifts agree, so they descend to \(C\). The sole possible ramified prime is over two, since the power-basis discriminant of \(\zeta\) is a power of two. Two is totally ramified in the cyclotomic tower. At its unique prime \(P\), the normalized \(K\)-valuation of \(\beta\in F^+\) is divisible by \([K:F^+]=4\). Hence \(2v_P(J)=-v_P(\beta)\) makes \(v_P(J)\) even, exactly the condition for descent to \(F\). Thus \(CR=J\), and contraction gives \(\beta C\bar C=O_F\). Multiplication by \(q\) transports \((CR,\beta)\) to the input. The restricted metric on \(C\) is \(\operatorname{Tr}_{F/\mathbb Q}(\beta x\bar x)/(n/2)\).

For injectivity, suppose two extended \(F\)-pairs are isometric by \(v\in K^\times\). Their ideals are \(\kappa\)-stable, so \(v/\kappa(v)\) is a unit. Their weights are in \(F\), so this unit has absolute square one. Write \(v/\kappa(v)=\zeta^h\). Its \(\kappa\)-norm is one, forcing \(h\) even. The image of \(\eta\mapsto\eta/\kappa(\eta)\) on \(\mu(K)\) consists of precisely the even powers. Removing such a root from \(v\) gives an isometry in \(F^\times\). Contracting the ideal equality proves injectivity. Failure of the initial isometry test excludes an extended class. Field arithmetic, fixed subspaces, ideal contraction and the transport have polynomial bit cost using rational and integral linear algebra. The input ideal need never be factored.

## What descends for paired switches

For a Jacobi-normalized paired mask, \(U\bar U=R\) and \(\sigma U=\bar U=U^{-1}\). Thus \(\kappa U=U\). The native split support gives \(U=BR\) with \(B=U\cap F\). The relative ideal norm gives \(N_{K/F}U=B^2\). The exceptional field and this squared identity were already identified in the repo. Given a hidden normalized chart \(I=zU,\ \alpha z\bar z=1\), descent constructs \((uB,1/(u\bar u))\) for some \(u\in F^\times\). It recovers the Hermitian class of \(B\) directly. Knowledge of \(z\), the class-group order, and an inverse to squaring are unnecessary. [Earlier exceptional-field norm and class recovery](SCATTERED_SWITCH_CLASSES.md)

All other proper relative ideal norms of the native \(U\) cancel. A subgroup of \(\operatorname{Gal}(K/\mathbb Q)\) different from \(1,\langle\kappa\rangle\) contains either \(c\) or \(\sigma\), both of which invert \(U\). Inside cyclic \(F\), every nontrivial subgroup contains \(c|_F\), so every proper relative norm of the native \(B\) cancels as well. The adaptive tower algorithm can read nonnegative counts under its oriented-switch hypotheses. A hidden representative of the descended class still has an unknown scalar, even when its metric weight equals one. [Adaptive oriented-switch theorem](ADAPTIVE_SWITCH_LOCATION.md)

## A local obstruction after descent

Let \(U,V\) be paired masks at the same completely split odd prime \(p\). At primes \(Q\mid p\) of \(F\), the difference \(d_Q=v_Q(V\cap F)-v_Q(U\cap F)\) satisfies \(d_{\bar Q}=-d_Q\) and \(|d_Q|\le2\). Put \(D=\max_Q|d_Q|\). By CRT in \(O_F\), choose \(a\ne0\) satisfying
\[
 a\equiv p^{\max(d_Q,0)}\pmod {Q^{D+1}}
 \qquad\text{for every }Q\mid p .
\]
The congruences prescribe the exact valuations since \(p\) is unramified. HNF gives a representative modulo \(p^{D+1}O_F\) with polynomial bit size in the degree and \((D+1)\log p\). For named split roots the ideals \(Q\) are obtained by contraction. Set \(w=a/\bar a\). Then \(v_Q(w)=d_Q\), \(w\bar w=w\sigma(w)=1\), and \(\kappa w=w\).

Consequently \(wU\) is marked-isometric to \(U\) with the same metric weight and semilinear action. Its localization at **every** prime over \(p\) is that of \(V\). Even the product \((wU)\sigma(wU)\) is identical to \(U\sigma U\). Sums, intersections and contractions computed solely from those local ideals therefore return the data of \(V\). The exceptional norm changes by the principal factor \(w^2\), preserving its Hermitian class. The adjustment may introduce primes away from \(p\). The global Hermitian class retains information about those primes, and two nonisometric masks still have different global classes. [Paired inputs with different certified minima](PAIRED_SWITCH_PLACEMENT_AUDIT.md)

The descended lattice has rank \(n/2\) and is naturally marked by \(O_F\). Multiplication by \(\zeta\) acts only after extending it back to \(K\). Descent alone gives no equality between the child and parent minima. For two certified masks the eigenspace check proves that the child attains the parent minimum. General short-vector search and recovery of the original \(p\)-supported representative require additional information. [Finite eigenspace diagnostic](PAIRED_SWITCH_PLACEMENT_AUDIT.md)
