# Finding a shortest vector from fixed-temperature theta values on congruence sublattices

Let \(L\) be a positive integral unimodular lattice of ordinary dimension \(n\), given by its Gram matrix in an integral basis of bit length \(\beta\). Put \(m=2^{\lceil\log_2\max(2,n)\rceil}\) and \(y=(m+1)/m\). A deterministic algorithm recovers an actual shortest vector using \(O(n^3)\) scalar values at the **same** temperature \(iy\). Each query specifies an ordinary homogeneous sublattice of \(L\) and asks for

\[
       \Theta_{kT}(iy)=\sum_{x\in T}\exp(-\pi y k^2 q(x))
\]

to absolute error \(2^{-P}\). The integer \(k=O(\sqrt{n\log(2n)})\) is shared by all calls, \(P=O(n^2\log(2n))\), and \(3pL\subseteq T\subseteq L\) for a prime \(p=O(n)\). The algorithm supplies an integral basis for each \(kT\). Its other deterministic bit costs are polynomial in \(n,\beta\). If \(G\) is the ordinary Gram matrix of \(kT\), then \(2(3pk)^2G^{-1}\) is even integral, since \(3pk(kT)^{\#}\subseteq L=L^{\#}\). In the convention with even Gram \(2G\) and nome \(e^{2\pi i\tau}\), the level divides \(4(3pk)^2\). The index can grow exponentially. A marked input also admits this reduction when the evaluator accepts these ordinary sublattices.

The one-temperature CM theorem reads the minimum and its multiplicity from the unscaled theta value of a unimodular lattice. Here the additional congruence calls identify the word even with arbitrarily many tied minima. The bounded-minimum reduction to free even unimodular marked decisions uses a different family of queries. [Unimodular CM readout](THETA_READOUT_AT_A_RATIONAL_IMAGINARY_TIME.md) · [Free even unimodular decision targets](../../BOUNDED_MINIMUM_FREE_EVEN_DECISION.md)

## A uniform decision at the source grade

Write \(\mu=\min_{x\in L\setminus\{0\}}q(x)\). Integrality gives \(\mu\ge1\), and Minkowski's cube bound gives \(\mu\le n\). For every queried \(T\), packing disjoint open balls of radius \(1/2\) gives \(\#\{x\in T:q(x)=s\}\le (1+2\sqrt{s})^n\).

Take \(c=n\lceil\log_2(4n+12)\rceil+6\), \(k=\lceil\sqrt c\rceil\), \(P=8nk^2+10\), and \(u=\exp(-\pi y k^2)\). For \(1\le j\le n\), the contributions at grades strictly above \(j\), divided by \(u^j\), total at most

\[
 (2n+5)^n \sum_{t\ge1}(2^nu)^t <1/16.
\]

Indeed \(1+2\sqrt{j+t}\le(2n+5)2^t\) and \(u\le2^{-c}\). If \(T\) has a nonzero vector of grade at most \(j\), its contribution is at least \(u^j\). Compare \(\Theta_{kT}(iy)-1\) with \(u^j/2\). Since \(y\le3/2\) and \(\pi y/\log 2<7\), the oracle error and a further \(2^{-P}\) absolute error in the threshold leave the comparison strict. The public exponential and integer arithmetic take polynomial bit time. One call with \(T=L\) and these comparisons gives \(\mu\). Each subsequent call tests whether a homogeneous sublattice retains a source winner.

## Isolating an antipodal pair

Over \(\mathbb F_p\), a space of dimension at least two is covered by \(p+1\) hyperplanes. In any two independent linear coordinates \(s,t\), take \(s=a t\) for \(a\in\mathbb F_p\) and \(t=0\). Starting from a space with an affordable nonzero word, test the inverse images of these hyperplanes and keep one that retains grade \(\mu\). Each step drops dimension by one.

First do this in \(L/3L\). No winner lies in \(3L\). In at most \(4(n-1)\) calls this gives a line and its inverse image \(M\), which contains a source winner \(w\). Every source winner in \(M\) is \(w\) or \(-w\). Indeed two nonzero residues on this line agree up to sign. If their representatives were distinct up to sign, their appropriate nonzero sum or difference divided by three would be in \(L\) with length at most \(2\sqrt{\mu}/3\).

For each further prime \(p\ne3\), start over with this *same* \(M\). Its reduction surjects onto \(L/pL\), since \(3L\subseteq M\). The tested lattices are \(M\cap\operatorname{red}_p^{-1}(V)\), beginning with \(V=L/pL\). All contain \(3pL\). The same refinement in at most \((p+1)(n-1)\) calls gives the projective line of \(w\bmod p\). Primitivity of a shortest vector ensures its reduction is nonzero at every prime. Thus all retained lines describe the same unknown antipodal pair, regardless of any choices made at the ternary stage.

## Recovering the word over the integers

Use consecutive primes \(p\ne3\) until their product \(D\) exceeds \(2^{(n-1)/2}n\). Primes of size \(O(n)\) suffice. For an elementary bound take the smallest even \(X\ge\max(2^{14},4n+16)\). The central binomial coefficient is at least \(2^X/(X+1)\), and each prime \(p\) occurs in it to exponent at most \(\lfloor\log_p X\rfloor\) by the factorial valuation formula. All factors beyond one copy of each prime contribute at most \(X^{\sqrt X}\). Thus the product of primes through \(X\) exceeds \(2^{X/2}\); omitting 3 leaves the required margin. Trial division suffices here. The total number of calls is bounded by \(1+4(n-1)+(n-1)\sum_{p\le X}(p+1)=O(n^3)\).

Intersect the inverse images of the resulting lines in \(L\) by integer linear algebra, obtaining \(T_*\) containing \(w\). For any \(v\in T_*\), every coordinate of \(v\wedge w\) in the original integral exterior basis is divisible by \(D\). The induced Gram on \(\bigwedge^2L\) is integral, so \(v\) independent of \(w\) would satisfy

\[
      D\ \le\ \|v\wedge w\|\ \le\ \|v\|\sqrt\mu .
\]

The first ordinary \(3/4\)-LLL vector of \(T_*\) has length at most \(2^{(n-1)/2}\sqrt\mu\). It lies on \(\mathbb Qw\) by the strict product bound. Divide its coordinates by their gcd in the original lattice basis and check the resulting grade is \(\mu\). Dimension one has the same conclusion directly. All modular kernels are formed in the written basis. Their indices divide powers of \(3p\) at a single query and of \(D\) at the final intersection, so their HNF bases and the Grams for exact LLL have polynomial written bit length.

The intermediate hyperplanes depend on the physical ordinary coordinates. Closure under the cyclotomic mark can fail already at the ternary isolation step. The result specifies the extra scalar evaluation domain that suffices for search. Availability of an evaluator only on canonical unitary ideal classes leaves this operation open.
