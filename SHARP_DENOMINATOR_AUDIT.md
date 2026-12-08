# Independent denominator-energy audit

The proof in [SHARP_DENOMINATOR_ENERGY_GAP.md](SHARP_DENOMINATOR_ENERGY_GAP.md) passes independent checks, including arbitrary module rank, integral parts, both endpoints, and the equality classification. For a nonintegral vector with denominator ideal of norm \(1<H\le2^n\), its squared coefficient length satisfies
\[
q_n(x)\log_2H\ge n/4.
\]
The upper bound on \(H\) is necessary for this product inequality: the rational element \(1/3\) is a counterexample if it is dropped. The derived shell exclusion for caps \(E\ge1/4\) does not need that upper bound, because larger denominators already exceed the shell's asserted lower bound.

The cyclic support argument is a special case of conditional entropy fractional packing. For uniform \(X\) on the finite group \(M\), the logarithm of the subgroup supported on \(T\) equals \(H(X_T\mid X_{T^c})\). Apply the lower inequality with weight \(1/s\) to the cyclic translates of a support of size \(s\). This gives the exact support inequality used in the note. The elementary telescoping proof can remain; the entropy precedent should be cited. [Madiman–Tetali, equation (8)](https://doi.org/10.1109/TIT.2010.2046253)

The subsequent norm estimate, denominator contraction and dyadic crossing are sound. The ratio \(W_h/h\) decreases by at most a factor two at each step, so it reaches \([1/2,1]\). The minimum of \(z2^{-2z}\) on this interval is \(1/4\). An odd prime remains in every contracted denominator, excluding both equality endpoints. Equality for a purely dyadic denominator occurs precisely for one coordinate track with coefficients \(\pm1/2\) on a single residue class modulo a dyadic divisor of \(n\).

There is stronger prior information for a **fixed pure dyadic denominator**. Put \(\pi=1-\zeta\). For \(D(x)=\pi^aR\), \(1\le a\le n\), some coordinate of \(2x\bmod2\) has exact \((1+X)\)-valuation \(n-a\). The classical weight-retaining theorem implies minimum energy
\[
\min_{D(x)=\pi^aR}q_n(x)=2^{\operatorname{popcount}(n-a)}/4.
\]
Half the binary coefficient lift of \((1+X)^{n-a}\) attains it. This is a consequence of an established coding theorem, not a new endpoint result. The support-times-orbit-dimension argument also has an established general formulation. [Massey–Costello–Justesen, Theorem 1.1 and Lemma 1](https://backend.orbit.dtu.dk/ws/files/4637283/J%C3%B8rn.pdf#page=3) · [Goldstein–Guralnick–Isaacs, Theorem B](https://arxiv.org/abs/math/0310169)

For coprime integral ideals \(A,B\), the shell of \(AB^{-1}\) through energy \(E\ge1/4\) equals that of \(A\) whenever \(4E\log_2 NB<n\); equality in the threshold is allowed if \(NB\) has an odd prime factor. With \(NA\) quasipolynomial and \(NB<\exp(cn/\log n)\) for a sufficiently small constant relative to the numerator bound, a collision bound supplies a logarithmic energy cap, and integer coefficient enumeration gives deterministic quasipolynomial exact SVP. Denominator primes may occur in arbitrary positions. Supplied coefficient coordinates remain essential to this algorithmic statement.

For arbitrary conjugate switches, this can remove the negative checks through a larger range, but the positive-check minimum still has to be solved. No general quasipolynomial solver follows from shell equality alone. The bounded literature search found no earlier statement of the uniform arbitrary-denominator product bound; that is the plausible novelty, together with its shell consequences, rather than the entropy inequality or pure dyadic case. The separate replay was rerun by the independent audit agent, including the dimension-1024, prime-12289 example and all its original checks.
