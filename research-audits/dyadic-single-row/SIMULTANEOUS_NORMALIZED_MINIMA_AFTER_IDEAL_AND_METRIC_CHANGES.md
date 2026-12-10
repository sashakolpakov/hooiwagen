# Simultaneous normalized minima for arbitrary ideal and metric changes

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), \(F=K^+\) of degree \(d=n/2\), and \(R=O_K\). Consider a uniform ordinary class in \(\mathcal H=(1-\mathrm{conj})\operatorname{Cl}(K)\) and any of its canonical unitary representatives \(I\bar I=R\). For a positive vector \(\alpha=(\alpha_\sigma)_{\sigma:F\to\mathbb R}\) put
\[
  q_\alpha(x)=d^{-1}\sum_\sigma\alpha_\sigma\,\sigma(x\bar x),
  \qquad A_\alpha=\big(\prod_\sigma\alpha_\sigma\big)^{1/d}.
\]
Fix, independently of the sampled class, a family \(\mathscr B\) of at most \(e^{bn}\) pairs \((B,\alpha)\), where \(b\ge0\) is fixed and \(B\) is any nonzero fractional \(R\)-ideal. Its positive absolute norm \(NB\) may be rational. Norms, coordinate heights and ratios of embedding weights have no numerical upper bound here. There is a constant \(c_b>0\) such that, with exceptional fraction at most \(e^{-2n}\) for all sufficiently large \(n\), simultaneously for every pair and every canonical representative,
\[
       c_b n\,g(B,\alpha)<\mu(B^{-1}I,q_\alpha)
                           \le n\,g(B,\alpha),\qquad
       g(B,\alpha)=A_\alpha(NB)^{-2/n}.                                    \tag{1}
\]
Thus an adaptive choice from this prescribed family retains the bound. The class itself may determine the choice inside the family. A family chosen after the class without an independent restriction on its collective range has different quantifiers.

The ordinary covolume for \(q_\alpha\) on \(B^{-1}I\) is \((NB)^{-1}\prod_\sigma\alpha_\sigma\). Indeed \(NI=1\) and each complex coordinate scaled by \(\sqrt{\alpha_\sigma}\) contributes the determinant factor \(\alpha_\sigma\). Consequently \(g\) is its squared root determinant, and the upper bound in (1) is Minkowski's cube bound.

## Profiles and integral cofactors

Use the established twisted real-ideal inequality with its absolute constant \(C\ge1\). For any fractional ideal \(J\) of \(F\), any positive real weights \(b_\sigma\), and \(A=(N_F J\prod b_\sigma)^{1/d}\), it gives
\[
  \#\{h\in J:d^{-1}\sum b_\sigma|\sigma h|\le T\}
           \le [C(1+T/(\sqrt d\,A))]^d .
\]
Its proof uses stability of the scaled CM extension and a Euclidean covering-radius bound, followed by counting disjoint cells in a cross-polytope. This is the positive-real subfield of a conductor \(4d\) ring, as required. [Counting a twisted real ideal, equation (2)](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md)

For \(x\ne0\) in \(B^{-1}I\), \(h=x\bar x\) lies in \(J=(N_{K/F}B)^{-1}\). Indeed \(B\bar B=(N_{K/F}B)R\) and extension followed by contraction preserves a fractional ideal of \(O_F\). The identity includes split primes, inert primes and the ramified dyadic prime, by the valuation formula \(e f=|D_{\mathfrak P}|\) in the quadratic Galois extension. Moreover \(N_F J=1/NB\). Taking \(b_\sigma=\alpha_\sigma\) makes \(A=g(B,\alpha)\). At \(T=\theta n g\), the number of possible profiles is therefore at most
\[
                    [C(1+\sqrt{2n}\,\theta)]^{n/2}.                       \tag{2}
\]

The ideal \(D=(x)B I^{-1}\) is integral even when \(B\) is fractional, directly from \(x\in B^{-1}I\). The integral product \(D\bar D=(h)B\bar B\) has norm at most \((\theta n)^n\) whenever \(q_\alpha(x)\le T\). Indeed AM–GM for the positive numbers \(\alpha_\sigma\sigma h\) gives \(N_K(h)\le(T/A_\alpha)^n\), and \(N_K(B\bar B)=(NB)^2\) cancels the remaining denominator factor exactly. At \(0<\theta\le1\), every nonzero ideal of norm at most \(n^n\) has at most \(e^{3n}\) divisors. The odd prime norms are at least \(2n+1\), so the sum of their exponents is at most \(n\); the sole dyadic exponent is at most \(n\log_2 n\). Thus \(2^n(1+n\log_2 n)\le e^{3n}\) suffices. Each possible \(D\) fixes the ordinary class \([I]=[B]/[D]\). This charges allocations across all actual representatives.

Let \(|\mathcal H|\ge n^{n/4}e^{-H_0n}\) for the absolute \(H_0\) supplied by the dyadic class-number estimate. Combining (2) and the divisor count gives the explicit failure bound
\[
       |\mathscr B| e^{(H_0+3)n}
              [C(n^{-1/2}+\sqrt2\,\theta)]^{n/2}.                         \tag{3}
\]
In particular choose \(c_b=(3C)^{-1}e^{-2(H_0+5+b)}\). At \(n\ge c_b^{-2}\), (3) is at most \(e^{-2n}\). This proves (1). With the split-prime class sampler, the probability of failure is \(O(e^{-2n})\), using one expected classical polynomial-bit-time draw. Checking that the sample is good is a separate task. The bank and the ideal factors counted in (3) are not enumerated by the sampler. Taking all integral \(B\) of norm at most \(e^{an}\) recovers and strengthens the elementary small-denominator bound, since their number is at most \(e^{(2a+\log\zeta(2))n}\). [Class-size estimate](../../IDEAL_CLASS_MINIMUM.md) · [Sampler and its per-class law](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md) · [Elementary denominator proof and split-site application](HIGH_MINIMA_AFTER_ALL_SMALL_IDEAL_DENOMINATORS.md)

## A marked dual pair at a tall split prime

Take a written odd split prime \(p\), a place \(P\mid p\), and the ordinary dual pair
\[
       U=P^{-1}I,\qquad V=(\bar U)^{-1}=\bar P I
\]
for the coefficient pairing. The normalized coefficient trace makes \(R\) self-dual. The formula for \(V\) follows from \(I\bar I=R\). Put \(\lambda=2^k\) where \(k\) is the least integer with \(2^{kn}\ge p^2\). Use the scalar metrics \(\lambda q_0\) and \(\lambda^{-1}q_0\). In normalized coefficient space \(\sqrt\lambda\,U\) and \(V/\sqrt\lambda\) are exact Euclidean duals. For the first \(g=\lambda p^{-2/n}\in[1,2)\), and the other has reciprocal scale. Taking the two pairs \((P,\lambda)\) and \((\bar P^{-1},\lambda^{-1})\) in (1) gives squared minima at least \(c_b n/2\) simultaneously, irrespective of the height of \(p\). One draw works for up to exponentially many prescribed such primes, places and shapes at the corresponding fixed \(b\). The lattices, rational Grams and mark are computed by ideal arithmetic, conjugation, and integer comparison with \(p^2\), in polynomial time in \(n,\log p\) and the written bases. No extraction of a real \(n\)-th root is required.

An unscaled variant uses an equal-norm exchange. If \(Q\mid p\) belongs to a different reciprocal pair, the pair \((Q/P)I,(\bar P/\bar Q)I\) is dual for \(q_0\), both ideals have norm one, and (1) gives simultaneously linear squared minima. Generally these exchanged ideals do not satisfy the canonical unitary identity individually. These dual pairs certify high physical costs for the two specified constituents. For example \(\lambda U\bar U=\lambda(P\bar P)^{-1}\) still has negative valuation at \(P\); the scaled \(U\) is not itself an integral unimodular summand. A use as ordinary integral padding must account for the gluing and for mixed words.

There is a quantitative restriction on a literal integral completion at a tall prime. Let \(Y\) be unimodular in a physical orthogonal space \(V_s\perp V_a\), with \(\dim V_a=t n\), and suppose \(Y\cap V_s=L_F\) is a full-rank index-\(m\) sublattice of an original unimodular source \(L\). The orthogonal projection of \(Y\) on \(V_a\) has covolume \(1/m\), by completing a basis of the primitive exact section \(L_F\) to a basis of \(Y\). Its squared minimum is at most \(tn\,m^{-2/(tn)}\). Thus at fixed \(t\) and \(\log m/n\to\infty\), a proof discarding every nonzero projected padding vector by an independent lower bound \(>C n\) cannot apply. This bound on the projection does not assert that a short projection has a short joint lift. Equation (1) likewise gives no digit or word at the true original minimum.
