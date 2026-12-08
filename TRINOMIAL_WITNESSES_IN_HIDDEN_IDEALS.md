# Finding shortest vectors from ternary words in hidden ideal charts

Let $R=\mathbb Z[\zeta]$, where $\zeta$ has order $2n$ and $n$ is a power of two. The input is a positive integral Gram matrix and its cyclotomic action of field rank one. Divide the Gram by its integer content. A rational field basis computed from the action writes the primitive squared norm on a fractional ideal $I$ as $q(x)=\operatorname{av}(\alpha x\bar x)$, where $\operatorname{av}$ is normalized trace. Write $S$ for the input length in bits.

Suppose a word $w$ has $q(w)\le E$. In some unknown marked chart assume

$$
       zI=B/\bar B,\qquad zw=f=1+s\zeta^a+t\zeta^b ,
       \qquad 0<a<b<n,\quad s,t\in\{1,-1\}.
$$

A signed rotation of $w$ is allowed. Take $B$ integral and coprime to $\bar B$ by cancelling common valuations. Then $f\in B$. The physical metric in this chart can have arbitrary condition number. The word $w$ can lie above the first shell.

**Theorem.** Either of the following conditions suffices to recover the *entire* shortest shell in the original coordinates.

1. For all nonzero integer pairs with $\max(|u|,|v|,|u+v|)\le8$, one has $ua+vb\not\equiv0\bmod n$. The ideal $B$ is arbitrary. Of the $\Theta(n^2)$ exponent pairs, only $O(n)$ fail this frequency test.
2. Suppose $\gcd(a,b,n)=1$. Fix $0<\eta<2$. Allow every squarefree choice of factors above rational primes $p\le n^{2-\eta}$, together with arbitrary exponents above at most $l$ exceptional rational primes of any height. The exceptional primes can also be small. In this case all exponent pairs are covered.

For primitive pairs and dyadic $n\ge64$, the first condition can be replaced by an exact classification. Exactly $21n/2$ signed primitive supports have $|Nf|^{2/n}>2$. Every other signed primitive support has $|Nf|^{2/n}<1.995$. The exceptions have four types, up to permuting terms, scalar rotation, Galois action and the specified torsion phases. The proof examines 29 univariate signatures using exact resultants and certified root intervals. At $n=64$, 5,280 signed primitive supports pass and 672 fail the index test. The second condition above applies to all four exceptional types. [Classification and exact counts](research-audits/sparse-prime-charts/RESONANT_MAHLER_SIGNATURES.md)

No chart, word, prime, physical metric multiplier, or prime allocation is supplied. With the promised budgets $E,l$ the respective costs are at most

$$
   \exp\big(O_\eta(E^2\log^2(2n)+(l+1)\log(2n))\big)\operatorname{poly}(S)
$$

in expected quantum time on the family, with zero error. Use $l=0$ in the first case. In particular polylogarithmic $E,l$ give quasipolynomial time. The frequency count is over coefficient patterns. It makes no assumption about how frequently an ideal class has such a word.

One of the four exceptional types has $X=|Nf|=2^{n/2}+1$ for $n\ge64$. Without any restriction on its prime factors, the near-threshold norm algorithm gives $\exp(O(n^{8/9}+E^2\log^2(2n)))\operatorname{poly}(S)$ for this type. It returns to quasipolynomial time, for polylogarithmic $E$, if a polylogarithmic number of conjugate-prime pairs account for $\Omega(n/\operatorname{polylog} n)$ of the log cofactor weight, with a fixed logarithmic exponent. This test uses the candidate profile and ideal on the actual input. [Transition at the norm threshold](NORM_COMPLETION_TRANSITION.md)

## The generic case

The integral profile $h=\alpha w\bar w$ has mean $q(w)$. The Fourier enumeration lists all candidate positive profiles through $E$ in $\exp(O(E^2\log^2(2n)))\operatorname{poly}(S)$ classical time. A candidate calls the prescribed-norm algorithm on $I$ and $h/\alpha$ after checking integral cofactor data and $X^{2/n}\le1.995$, where $X$ is the norm of the required integral cofactor. For a true word, $X=N((w)/I)$. Since $N(B/\bar B)=1$, we have **$X=|N f|$** even when the physical metric is unknown. Equivalently $X^{2/n}=\operatorname{GM}(h)/(\det G_{\rm primitive})^{1/n}$. [Fourier enumeration](FOURIER_SQUARE_RECOVERY.md) · [Unconditional prescribed-norm completion](DYADIC_NORM_COMPLETION.md)

To bound this index set $T=|1+U+V|^2$ on the two-dimensional unit torus. Its $j$-th moment is $\sum_{i=0}^j {j\choose i}^2{2i\choose i}$. All frequencies of $T^j$ have $\max(|u|,|v|,|u+v|)\le j$. The finite embedding average at $U=s\zeta^a,V=t\zeta^b$ agrees with the torus average through degree eight under the first condition. The polynomial of degree eight matching $\log$ and its derivative at $1/2,2,9/2,8$ and its value at $9$ majorizes $\log$ on $(0,9]$, by the sign of the Hermite interpolation remainder. Its integral computed from the eight moments is less than $\log(1.992)$. Hence $|N f|^{2/n}<1.992$. Each excluded relation accounts for at most $8n$ ordered exponent pairs by taking the kernel modulo $n$. [Derivation and exact rational certificate](research-audits/sparse-prime-charts/TRINOMIAL_MOMENTS.md)

The same acquisition principle applies to any fixed nonzero integer Laurent polynomial $F$ in $k$ variables of Mahler measure $M(F)<\sqrt 2$. For $T=|F|^2$, take an integer $L\ge\|F\|_1^2$. The polynomials $\log L-\sum_{j=1}^D(1-T/L)^j/j$ decrease to $\log T$ away from its zeros. Their torus integrals decrease to $2\log M(F)$ by monotone convergence applied to the nonnegative partial sums. Computable constant terms and rational logarithm bounds therefore give a finite $D$ and a rational $c<2$ for which the integral is below $\log c$. At every nonzero specialization $F(\zeta^{a_1},\ldots,\zeta^{a_k})$ avoiding the finitely many nonzero frequencies of that majorant modulo $n$, its finite embedding average gives the same upper bound. At most $O_F(n^{k-1})$ exponent tuples are excluded. The index identity and physical Fourier search apply if a word through $E$ has that specialization in a covolume-one ideal chart. This preprocessing is for a fixed polynomial. The theory of Mahler measure under monomial substitutions goes back to Boyd and Lawton. The one-sided moment bound here gives a finite algorithmic test. [Lawton, 1983](https://doi.org/10.1016/0022-314X%2883%2990063-X)

## What happens when the moment test fails

Fix one failed relation $(u,v)$ and assume $\gcd(a,b,n)=1$. Work over the algebraic closure of a finite field of odd characteristic. For a primitive $2n$-th root $r$ annihilating $f$, let $X=r^a,Y=r^b$. Then

$$
     Y=-t(1+sX),\qquad X^uY^v=(-1)^{(ua+vb)/n}.
$$

The rational function $X^u(1+sX)^v$ is nonconstant by its valuations at $0$ and $-1/s$. Its degree is the sum of the positive numbers among $u,v,-u-v$, hence is $\max(|u|,|v|,|u+v|)\le8$. There are at most eight choices of $X$, including in positive characteristic. Each determines $Y$ and then $r$, since the quotient of two primitive roots lies in the group of $n$-th roots and $\gcd(a,b,n)=1$. Thus the sum of the residue degrees of all prime ideals above any odd $p$ dividing $f$ is at most eight. Kelley and Owen's square-root bound for general trinomials uses ratios of roots. Here the short relation supplied by the moment test gives the constant bound. [Kelley–Owen, Journal of Symbolic Computation](https://doi.org/10.1016/j.jsc.2016.08.008)

At most four rational residue classes modulo $2n$ can occur, for $n\ge4$. Among $0,a,b$ one parity class has a single term, so $f(X)$ and $f(-X)$ cannot both vanish at a nonzero root in odd characteristic. If the order of $p\bmod 2n$ exceeded two, its subgroup in $\langle-1\rangle\times\langle5\rangle$ would contain $1+n$. Its Frobenius orbit would then contain both $r$ and $-r$. Also the prime above two does not divide $f$.

Set $P=n^{2-\eta}$, using a fixed smaller rational $\eta$ for an integer-power implementation if needed. Form $D$ by taking each prime ideal of $(f)$ above $p\le P$ once. With natural logarithms, the two bounds just proved give

$$
       \log ND\le32\big(P/(2n)+1\big)\log P=o(n).
$$

Test $(ND)^{2/n}\le3/2$ by integer arithmetic. The estimate guarantees it for all sufficiently large $n$ for the fixed $\eta$; the explicit displayed bound also gives an effective finite cutoff below which direct SVP suffices. Quantum factorization of $|N f|$ and standard ideal arithmetic provide the candidate prime list. Its log size in bits is polynomial since $\log|N f|=O(n)$. Verify the complete integer factorization, including primality.

For the exceptions enumerate up to $l$ rational primes in this list. At each of their at most eight sites try exponents between zero and the valuation of $f$, at most $O(n)$. Let $H$ be the guessed part of $B$. The true trial satisfies $B=HB_1$ with $B_1\mid D$. All rejected trials are included in $n^{O(l+1)}$.

## Recovering one physical word

For each enumerated profile $h$ and signed trinomial $f$, put $\beta=h/(f\bar f)$. Test total positivity and $\alpha I\bar I=\beta R$. On success construct

$$
      I'=(\bar H/H)I,\qquad M=(\bar D)^{-1}(I')^{-1}.
$$

Request elements $v\in M$ with $v\bar v=\alpha/\beta$. The norm of the required cofactor is $ND$ on every trial since $I'\bar I'=I\bar I=(\beta/\alpha)R$. The norm-completion theorem therefore prices false trials too. On the true trial the chart multiplier $z$ satisfies the equation, and $zI'=B_1/\bar B_1\subseteq(\bar D)^{-1}$. Test $f/v\in I$ and its physical primitive energy through $E$. Any passing word suffices. If $B$ is fully guessed, one can take $D=R$ and use classical prescribed-generator recognition. This latter argument also works for an enumerated integral probe of any bounded coefficient norm if $B$ has only a few prime-ideal factors: factor the probe, try its sparse ideal divisors and verify the transported word. [Lenstra–Silverberg, prescribed generators](https://arxiv.org/abs/1706.07373)

For any verified word $w'\ne0$, its $n$ rotations are independent and are dual vectors for the integral primitive Gram. The dual of their integer span contains $I$. A reversed dual basis has every Gram–Schmidt length at least $1/\sqrt{q(w')}$. Enumerate this superlattice through squared norm $q(w')$ and test membership in $I$. In Fincke–Pohst enumeration a choice other than the nearest coefficient costs at least $1/(4q(w'))$, allowing at most $4E^2$ such deviations along a branch. There are $O(1+E)$ possible integers at any position. This gives $n^{O(1+E^2)}(1+E)^{O(1+E^2)}$ prefixes. For $E>n$ direct $2^{O(n)}$ SVP suffices. The enumeration certifies the entire shortest shell even if quantum candidate lists were incomplete. Repeat an epoch until one word passes; the true trial has constant success probability. For strict time caps, truncation gives bounded error on the promise. [Fincke–Pohst enumeration](https://doi.org/10.1090/S0025-5718-1985-0777278-8)

## Verification and limits

On a degree-32 nonprincipal order-17 example a blind classical check rejected sixteen prime ideals. The seventeenth supplied a word of squared length three. Enumeration recovered all 1,024 signed shortest vectors, including 832 fractional words in the recovered chart. Exactly 448 of the 1,024 have the same Hermitian value as some integral ternary word. The test used an exact ellipsoid for the finite prescribed-generator calculation. The moment calculation has a separate exact replay. Both run on classical hardware. [Blind check and counts](research-audits/sparse-prime-charts/RESULTS.md) · [Independent profile comparison](research-audits/trace-three-classes/RESULTS.md)

The degree-32 successful probe also passes the original norm-index test directly. There are examples where *every* minimum fails that test. At $(n,p)=(512,34303)$ and $(1024,21503)$ take $P=(p,\zeta^2-\zeta-1)$ and $U=P/\bar P$. In each case the shortest vectors are exactly the $2n$ signed rotations of $1+\zeta-\zeta^2$. Their original cofactor ratio exceeds $2.6$. Guessing the one prime makes the auxiliary norm problem have cofactor one. A denominator inequality and an exhaustive search over signed powers in a finite field certify the shells. Earlier bounded-index algorithms also cover these finite examples. Separately, the modular-root estimate was checked on 48,132 primitive resonant probes through degree 256, including nonsplit primes and 90 probes in small degrees where the numerical cover cutoff fails. [First-shell certificates in degrees 512 and 1024](research-audits/sparse-prime-charts/EXCEPTIONAL_MINIMA.md) · [Root counts and finite-cutoff tests](research-audits/sparse-prime-charts/RESONANT_SITES.md)

The short probe is an existence hypothesis. A canonical unimodular rank-one lattice that contains an integral ternary probe in some chart has a word through three. Earlier norm-at-most-two recognition already determines its numerical minimum when it is nonprincipal. The result here recovers physical vectors. The generic branch uses the existing class-independent norm algorithm and proves that it applies from the support frequencies. No argument here supplies a ternary or physically low-energy probe for arbitrary marked ideals.
